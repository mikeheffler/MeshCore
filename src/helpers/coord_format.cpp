// Coordinate format conversions for MeshCore.
//
// UTM/MGRS math uses the standard Transverse Mercator projection on the
// WGS84 ellipsoid. The projection follows the formulation in DMA TM 8358.2
// and the USGS reference implementation (Chuck Taylor, public domain).
//
// Accuracy goal: within a few meters of authoritative references
// (CalTopo, Garmin) for points in the standard UTM range
// (latitudes -80 to +84). Outside that range we fall back to a
// "out of range" indicator since UTM is not defined.

#include "coord_format.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

// WGS84 ellipsoid constants
static const double WGS84_A     = 6378137.0;          // semi-major axis (m)
static const double WGS84_F     = 1.0 / 298.257223563;// flattening
static const double WGS84_E2    = WGS84_F * (2.0 - WGS84_F);  // eccentricity squared
static const double UTM_K0      = 0.9996;             // UTM scale factor
static const double UTM_FE      = 500000.0;           // false easting
static const double UTM_FN_S    = 10000000.0;         // false northing (southern hemisphere)
static const double DEG2RAD     = 0.017453292519943295; // pi/180

// MGRS 100km square letter columns (by zone parity, A-Z minus I,O)
// Zones with (zone % 3) == 1: A..H
// Zones with (zone % 3) == 2: J..R (excluding I, O)
// Zones with (zone % 3) == 0: S..Z (excluding I, O)
static const char* MGRS_COL_LETTERS = "ABCDEFGHJKLMNPQRSTUVWXYZ";

// MGRS 100km square letter rows. Two patterns alternate by zone parity.
// Odd zones:  A..V (skip I, O)
// Even zones: F..V then A..E (skip I, O) — but we use the standard
// AA scheme below which is simpler and correct for most regions.
static const char* MGRS_ROW_ODD  = "ABCDEFGHJKLMNPQRSTUV";
static const char* MGRS_ROW_EVEN = "FGHJKLMNPQRSTUVABCDE";

// ---------------------------------------------------------------------
// Format dispatch
// ---------------------------------------------------------------------

const char* coordFormatLabel(int fmt) {
  switch (fmt) {
    case COORD_FMT_DD:   return "DD";
    case COORD_FMT_DMS:  return "DMS";
    case COORD_FMT_DDM:  return "DDM";
    case COORD_FMT_UTM:  return "UTM";
    case COORD_FMT_MGRS: return "MGRS";
    default:             return "?";
  }
}

void formatCoord(int fmt, double lat, double lon, char* line1, char* line2) {
  switch (fmt) {
    case COORD_FMT_DD:   formatDD  (lat, lon, line1, line2); return;
    case COORD_FMT_DMS:  formatDMS (lat, lon, line1, line2); return;
    case COORD_FMT_DDM:  formatDDM (lat, lon, line1, line2); return;
    case COORD_FMT_UTM:  formatUTM (lat, lon, line1, line2); return;
    case COORD_FMT_MGRS: formatMGRS(lat, lon, line1, line2); return;
    default:
      formatDD(lat, lon, line1, line2);
      return;
  }
}

// ---------------------------------------------------------------------
// Decimal Degrees
// ---------------------------------------------------------------------

void formatDD(double lat, double lon, char* line1, char* line2) {
  snprintf(line1, COORD_LINE_BUF_SIZE, "%.5f", lat);
  snprintf(line2, COORD_LINE_BUF_SIZE, "%.5f", lon);
}

// ---------------------------------------------------------------------
// Degrees / Minutes / Seconds
// ---------------------------------------------------------------------
// Example: 39 44 21.1 N
//          104 59 25.1 W

static void dmsParts(double v, int* deg, int* min, double* sec) {
  double abs_v = fabs(v);
  *deg = (int)abs_v;
  double m = (abs_v - *deg) * 60.0;
  *min = (int)m;
  *sec = (m - *min) * 60.0;
  // Carry rounding up to avoid 60.0 sec / 60 min artefacts after %.1f rounding
  if (*sec >= 59.95) {
    *sec = 0.0;
    (*min)++;
    if (*min >= 60) { *min = 0; (*deg)++; }
  }
}

void formatDMS(double lat, double lon, char* line1, char* line2) {
  int dla, mla, dlo, mlo;
  double sla, slo;
  dmsParts(lat, &dla, &mla, &sla);
  dmsParts(lon, &dlo, &mlo, &slo);
  char hla = (lat >= 0) ? 'N' : 'S';
  char hlo = (lon >= 0) ? 'E' : 'W';
  snprintf(line1, COORD_LINE_BUF_SIZE, "%d %02d %04.1f %c", dla, mla, sla, hla);
  snprintf(line2, COORD_LINE_BUF_SIZE, "%d %02d %04.1f %c", dlo, mlo, slo, hlo);
}

// ---------------------------------------------------------------------
// Degrees / Decimal Minutes
// ---------------------------------------------------------------------
// Example: 39 44.353 N
//          104 59.418 W

void formatDDM(double lat, double lon, char* line1, char* line2) {
  double abs_la = fabs(lat);
  double abs_lo = fabs(lon);
  int dla = (int)abs_la;
  int dlo = (int)abs_lo;
  double mla = (abs_la - dla) * 60.0;
  double mlo = (abs_lo - dlo) * 60.0;
  // Guard against rounding up to 60.000
  if (mla >= 59.9995) { mla = 0.0; dla++; }
  if (mlo >= 59.9995) { mlo = 0.0; dlo++; }
  char hla = (lat >= 0) ? 'N' : 'S';
  char hlo = (lon >= 0) ? 'E' : 'W';
  snprintf(line1, COORD_LINE_BUF_SIZE, "%d %06.3f %c", dla, mla, hla);
  snprintf(line2, COORD_LINE_BUF_SIZE, "%d %06.3f %c", dlo, mlo, hlo);
}

// ---------------------------------------------------------------------
// UTM (Transverse Mercator on WGS84)
// ---------------------------------------------------------------------
// Uses the series expansion from DMA TM 8358.2 / Snyder, working in
// double precision. Sufficient for ~1m accuracy across the valid
// UTM range (-80 to +84 latitude).

// Compute UTM zone number from longitude (with the standard exceptions
// for Norway zone 32 and the Svalbard zones 31, 33, 35, 37). Does not
// implement the polar UPS regions; caller should range-check latitude.
static int utmZone(double lat, double lon) {
  // Normalize longitude to [-180, 180)
  while (lon >= 180.0) lon -= 360.0;
  while (lon < -180.0) lon += 360.0;

  int zone = (int)floor((lon + 180.0) / 6.0) + 1;

  // Norway exception
  if (lat >= 56.0 && lat < 64.0 && lon >= 3.0 && lon < 12.0) {
    zone = 32;
  }
  // Svalbard exceptions
  if (lat >= 72.0 && lat < 84.0) {
    if      (lon >= 0.0  && lon <  9.0)  zone = 31;
    else if (lon >= 9.0  && lon < 21.0)  zone = 33;
    else if (lon >= 21.0 && lon < 33.0)  zone = 35;
    else if (lon >= 33.0 && lon < 42.0)  zone = 37;
  }
  return zone;
}

// MGRS-style latitude band letter (C..X, skipping I and O).
// X spans 8 degrees (72..84); all others are 8-degree bands starting at -80.
static char utmLatBand(double lat) {
  if (lat < -80.0 || lat > 84.0) return '?';
  static const char* bands = "CDEFGHJKLMNPQRSTUVWX";
  int idx;
  if (lat >= 72.0) {
    idx = 19;  // X
  } else {
    idx = (int)floor((lat + 80.0) / 8.0);
    if (idx < 0) idx = 0;
    if (idx > 19) idx = 19;
  }
  return bands[idx];
}

// Core lat/lon -> UTM (easting, northing, zone). Returns false if out of range.
static bool latLonToUTM(double lat, double lon, double* easting, double* northing,
                        int* zone, char* band) {
  if (lat < -80.0 || lat > 84.0) return false;

  *zone = utmZone(lat, lon);
  *band = utmLatBand(lat);

  double lon0_deg = (*zone - 1) * 6.0 - 180.0 + 3.0;  // central meridian
  double lat_rad  = lat * DEG2RAD;
  double lon_rad  = lon * DEG2RAD;
  double lon0_rad = lon0_deg * DEG2RAD;

  double e2 = WGS84_E2;
  double ep2 = e2 / (1.0 - e2);

  double sinL = sin(lat_rad);
  double cosL = cos(lat_rad);
  double tanL = sinL / cosL;

  double N = WGS84_A / sqrt(1.0 - e2 * sinL * sinL);
  double T = tanL * tanL;
  double C = ep2 * cosL * cosL;
  double A = cosL * (lon_rad - lon0_rad);

  // Meridional arc M (Snyder eq. 3-21)
  double M = WGS84_A * (
      (1.0 - e2/4.0 - 3.0*e2*e2/64.0 - 5.0*e2*e2*e2/256.0) * lat_rad
    - (3.0*e2/8.0 + 3.0*e2*e2/32.0 + 45.0*e2*e2*e2/1024.0) * sin(2.0*lat_rad)
    + (15.0*e2*e2/256.0 + 45.0*e2*e2*e2/1024.0) * sin(4.0*lat_rad)
    - (35.0*e2*e2*e2/3072.0) * sin(6.0*lat_rad)
  );

  double A2 = A*A, A3 = A2*A, A4 = A3*A, A5 = A4*A, A6 = A5*A;

  *easting = UTM_K0 * N * (
      A
    + (1.0 - T + C) * A3 / 6.0
    + (5.0 - 18.0*T + T*T + 72.0*C - 58.0*ep2) * A5 / 120.0
  ) + UTM_FE;

  *northing = UTM_K0 * (
      M + N * tanL * (
          A2 / 2.0
        + (5.0 - T + 9.0*C + 4.0*C*C) * A4 / 24.0
        + (61.0 - 58.0*T + T*T + 600.0*C - 330.0*ep2) * A6 / 720.0
      )
  );

  // Southern hemisphere: add false northing
  if (lat < 0) *northing += UTM_FN_S;

  return true;
}

void formatUTM(double lat, double lon, char* line1, char* line2) {
  double e, n;
  int zone;
  char band;
  if (!latLonToUTM(lat, lon, &e, &n, &zone, &band)) {
    snprintf(line1, COORD_LINE_BUF_SIZE, "out of range");
    line2[0] = 0;
    return;
  }
  // Round to whole meters; UTM is conventionally written without decimals
  long ei = (long)(e + 0.5);
  long ni = (long)(n + 0.5);
  snprintf(line1, COORD_LINE_BUF_SIZE, "%d%c %ldE", zone, band, ei);
  snprintf(line2, COORD_LINE_BUF_SIZE, "%ldN", ni);
}

// ---------------------------------------------------------------------
// MGRS
// ---------------------------------------------------------------------
// MGRS = UTM zone + lat band + 100km column letter + 100km row letter
//        + truncated easting + truncated northing (5 digits each = 1m)
// Column letter set repeats every 3 zones; row letter pattern alternates
// between odd and even zones. We use 5-digit precision (1 meter).

static char mgrsColumn(int zone, double easting) {
  // Column index: (floor(easting / 100000) - 1), then mod 8 within set,
  // then look up by zone parity offset
  int col = (int)floor(easting / 100000.0) - 1;
  if (col < 0) col = 0;
  if (col > 7) col = 7;
  int set = (zone - 1) % 3;  // 0, 1, 2
  // set 0 -> A..H (cols 0..7)
  // set 1 -> J..R minus I,O actually starts at index 8 in MGRS_COL_LETTERS (J)
  // set 2 -> S..Z (index 16)
  int idx = set * 8 + col;
  if (idx >= 24) idx = 23;
  return MGRS_COL_LETTERS[idx];
}

static char mgrsRow(int zone, double northing) {
  // Northing repeats every 2,000,000 m
  double n_mod = fmod(northing, 2000000.0);
  if (n_mod < 0) n_mod += 2000000.0;
  int row = (int)floor(n_mod / 100000.0);
  if (row < 0) row = 0;
  if (row > 19) row = 19;
  if (zone % 2 == 1) {
    return MGRS_ROW_ODD[row];
  } else {
    return MGRS_ROW_EVEN[row];
  }
}

void formatMGRS(double lat, double lon, char* line1, char* line2) {
  double e, n;
  int zone;
  char band;
  if (!latLonToUTM(lat, lon, &e, &n, &zone, &band)) {
    snprintf(line1, COORD_LINE_BUF_SIZE, "out of range");
    line2[0] = 0;
    return;
  }
  char col = mgrsColumn(zone, e);
  char row = mgrsRow(zone, n);
  // Truncate to 100km square; 5-digit precision = 1m
  long e5 = (long)e % 100000;
  long n5 = (long)n % 100000;
  if (e5 < 0) e5 += 100000;
  if (n5 < 0) n5 += 100000;
  snprintf(line1, COORD_LINE_BUF_SIZE, "%d%c %c%c", zone, band, col, row);
  snprintf(line2, COORD_LINE_BUF_SIZE, "%05ld %05ld", e5, n5);
}
 
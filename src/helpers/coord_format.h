#pragma once

// Coordinate format helpers for MeshCore companion device GPS display.
//
// All functions take latitude/longitude in decimal degrees (WGS84) and
// write two null-terminated strings sized to fit one row of a 128px OLED
// at the default font (~10 ASCII chars). Callers should pass buffers
// of at least COORD_LINE_BUF_SIZE bytes.
//
// Behavior is deterministic and self-contained. No dynamic allocation.

#define COORD_LINE_BUF_SIZE 24

// Pref values for NodePrefs::gps_coord_format
#define COORD_FMT_DD     0
#define COORD_FMT_DMS    1
#define COORD_FMT_DDM    2
#define COORD_FMT_UTM    3
#define COORD_FMT_MGRS   4
#define COORD_FMT_COUNT  5

// Short label for the current format (e.g. "DD", "DMS", "UTM").
// Returns a static string; do not free.
const char* coordFormatLabel(int fmt);

// Format helpers. Each writes two lines into line1/line2 (each at least
// COORD_LINE_BUF_SIZE bytes). For formats that comfortably fit on one
// line (DD), line2 is set to an empty string.
void formatDD  (double lat, double lon, char* line1, char* line2);
void formatDMS (double lat, double lon, char* line1, char* line2);
void formatDDM (double lat, double lon, char* line1, char* line2);
void formatUTM (double lat, double lon, char* line1, char* line2);
void formatMGRS(double lat, double lon, char* line1, char* line2);

// Dispatch by format constant.
void formatCoord(int fmt, double lat, double lon, char* line1, char* line2);
 
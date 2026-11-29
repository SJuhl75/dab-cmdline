// ssrzrcv.cpp
/*
 *    Copyright (C) 2024 by Stefan Juhl
 *
 *    This file is for the extension of the DAB-library of Jan van Katwijk
 *
 */
#include <iostream>
#include <vector>
#include <cstring>    // std::memcpy (float32 decoding)
#include <mutex>
#include <thread>          // NTRIP-Server
#include <atomic>
#include <csignal>         // SIGINT/SIGTERM fuer sauberes Beenden
#include <sys/socket.h>
#include <netinet/in.h>
#include <unistd.h>
#include <arpa/inet.h>
#include <iomanip>  // Für std::hex und std::setw
#include <fstream>  // For std::ofstream
#include <chrono>
#include <algorithm>  // For std::sort
#include <map>        // For std::map
#include <set>        // For std::set
#include <bitset>     // For std::bitset
#include <bit>     // For std::popcount
#include <cmath>      // For std::pow
#include <array>
#include <cmath>
// DAB+ Emitter in Romainville (France) Broadcasting GNSS correction on channel 6B - 183.648 MHz, service called « teria »
/* Gemany SSRZ Coverage Area
   Latitude: 47° to 55° N (0.82 to 0.96 radians)
   Longitude: 6° to 15° E (0.10 to 0.26 radians)
   -> What is your SSRZ reference station or network center coordinates? That's the missing piece! */
// SAPOS Reference Point (Geographical center of Germany)
const double REF_LAT_DEG = 51.0 * M_PI / 180.0;  // 51°N - Center of Germany
const double REF_LON_DEG = 10.0 * M_PI / 180.0;  // 10°E - Center of Germany

// ** SSRZ via PPP-RTK-AdV via Channel 5C by Stefan Juhl

// External mutex declaration
extern std::mutex data_mutex;

// Declare a global or static variable to track low-rate message reception
static bool haveReceivedLowRateMessage = false;

/* RTKLIBEXPLORER https://rtklibexplorer.wordpress.com/2018/05/08/using-ssr-corrections-with-rtklib-for-ppp-solutions/
   "I used the CLK93 stream from CNES for an experiment to test how well RTKLIB handled the SSR corrections.
    It includes the Phase 1 and Phase 2 RTCM messages but not the Phase 3 messages.
    Here is the format of the the RTCM messages in the CLK93 data stream:
    1060 GPS orbits/clocks
    1066 GLONASS orbits/clocks
    1243 Galileo orbits/clocks
    1059 GPS code biases
    1065 GLONASS code biases
    1242 Galileo code biases
    1265 GPS phase biases (L1, L2, L5)
    1264 Ionosphere VTEC
    Europe: https://register.rtcm-ntrip.org/cgi-bin/registration.cgi?action=streamdetails&streamid=clk93"

    Note: RTKLIB only supports the Phase 1 RTCM messages

    https://gssc.esa.int/navipedia/GNSS_Book/ESA_GNSS-Book_TM-23_Vol_I.pdf
    https://gssc.esa.int/navipedia/GNSS_Book/ESA_GNSS-Book_TM-23_Vol_II.pdf
    https://gssc.esa.int/navipedia/GNSS_Book/CDROM_ESA_GNSS-Book_TM-23_Vol_II.iso

    https://dgk.badw.de/fileadmin/user_upload/Files/DGK/docs/c-864.pdf

    SSR and NeQuick corrections for RTKLIB = branch "ssr-nequick-merge" title: "David Moreno-Borràs"

    https://github.com/mbdavid2/RTKLIB/tree/ssr-nequick-merge
    NeQuickJRC -> https://github.com/odrisci/NeQuickJRC

    https://geo.hm.edu/projekte_de/projekt_detailseite_13696.de.html

#define MAX_SPH_HARM_COS_COEFF  156     // max number of cos spherical harmonics coeffs ((n + 1) * (n + 2) / 2 - (n - m) * (n - m +
#define MAX_SPH_HARM_SIN_COEFF  136     // max number of sin spherical harmonics coeffs ((n + 1) * (n + 2) / 2 - (n - m) * (n - m +
typedef struct {        // ionosphere spherical harmonics type
    float height_km;    // height of spherical harmonics
    int n_degree;       // degree of spherical harmonics
    int m_order;        // order of spherical harmonics
    double cos_coeff[MAX_SPH_HARM_COS_COEFF];  // cosine coefficients, ordered as C00,C10,C20,C30;C11,C21,C31;C22,C32 for N=3 and M=
    double sin_coeff[MAX_SPH_HARM_SIN_COEFF];  // sine coefficients, ordered as S11,S21,S31;S22,S32 for N=3 and M=2
} ionlayer_sphharm_t;

#define MAX_ION_LAYERS 4    // max number of ionosphere layers
typedef struct {
    int ref_epoch_s;        // reference epoch time (s)
    int update_interval_s;  // update interval
    int n_layers;           // number of layers
    ionlayer_sphharm_t ionlayers_sph_harm[MAX_ION_LAYERS]; // ionosphere spherical harmonics
} ssr_ion_t;

#define MAXCODE     70       // max number of obs code
typedef struct {             // SSR correction type
    gtime_t t0[6];           // epoch time (GPST) {eph,clk,hrclk,ura,bias,pbias}
    double udi[6];           // SSR update interval (s)
    int iod[6];              // iod ssr {eph,clk,hrclk,ura,bias,pbias}
    int iode;                // issue of data
    int iodcrc;              // issue of data crc for beidou/sbas
    int ura;                 // URA indicator
    int refd;                // sat ref datum (0:ITRF,1:regional)
    double deph [3];         // delta orbit {radial,along,cross} (m)
    double ddeph[3];         // dot delta orbit {radial,along,cross} (m/s)
    double dclk [3];         // delta clock {c0,c1,c2} (m,m/s,m/s^2)
    double hrclk;            // high-rate clock correction (m)
    float  cbias[MAXCODE];   // code biases (m)
    double pbias[MAXCODE];   // phase biases (m)
    float  stdpb[MAXCODE];   // std-dev of phase biases (m)
    double yaw_ang,yaw_rate; // yaw angle and yaw rate (deg,deg/s)
    uint8_t update;          // update flag (0:no update,1:update)
} ssr_t;

RTKLIB supported RTCM 3 messages (ref [7][10][15][16][17][18]) *DRAFT
*
*            TYPE       :  GPS   GLONASS Galileo  QZSS     BDS    SBAS    NavIC
*         ----------------------------------------------------------------------
*          SSR ORBIT    : 1057    1063    1240*   1246*   1258*     -       -
*              CLOCK    : 1058    1064    1241*   1247*   1259*     -       -
*              CODE BIAS: 1059    1065    1242*   1248*   1260*     -       -
*              OBT/CLK  : 1060    1066    1243*   1249*   1261*     -       -
*              URA      : 1061    1067    1244*   1250*   1262*     -       -
*              HR-CLOCK : 1062    1068    1245*   1251*   1263*     -       -
*              PHAS BIAS:   11*     -       12*     13*     14*     -       -
* Already Implemented in RTKLIB:
  - GPS:     1057, 1058, 1059, 1060, 11
  - GLONASS: 1063, 1064, 1065, 1066, 1067, 1068
  - Galileo: 1240, 1241, 1242, 1243, 1244, 1245, 12
  - QZSS:    1246, 1247, 1248, 1249, 1250, 1251, 13
  - BDS:     1258, 1259, 1260, 1261, 1262, 1263, 14

  https://kartverket.no/globalassets/forskning-og-utvikling/rapporter/hypos-work-package-2-gnss-ssr-additional-analyses.pdf
  HyPos-SSRZ = 98,9% RTK-Fix / April 2025
  HPE95: 0,035m / VPE95: 0,06m / MAX: 0,21m
  https://www.kartverket.no/globalassets/forskning-og-utvikling/rapporter/hypos-wp2-report-2024-12-1.pdf

  PPP-RTK with Rapid Convergence Based on SSR Corrections and Its Application in Transportation
  https://elib.dlr.de/197693/1/remotesensing-15-04770.pdf

  IDEA
  - Implent a SSRZ decoder in RTKLIB using RTCM 4090 message type with subtype 7 for Geo++ SSRZ messages -> STEP 2
*/

static const std::map<int, std::tuple<std::string, std::string>> table_10_1 = {
    // Idx // RINEX // GNSS
    { 1, {"G", "GPS"} },
    { 2, {"R", "GLONASS"} },
    { 3, {"E", "Galileo"} },
    { 4, {"J", "QZSS"} },
    { 5, {"S", "SBAS"} },
    { 6, {"C", "BDS"} },
    { 7, {"I", "NavIC"} },
};

typedef struct {
    //std::shared_ptr<void> sat_gr = nullptr;     // Satellite group definition
    //std::shared_ptr<void> md_gr = nullptr;      // Metadata group
    //std::vector<std::shared_ptr<void>> grid_gr; // Grid group
    void* sat_gr = nullptr;
    void* md_gr = nullptr;
    void* grid_gr = nullptr;
    int StreamID = 0; // Stream ID in Absence of ZM010 message
} metadata_t;

typedef struct {
    std::vector<std::vector<std::vector<void*>>> lr;    // Low rate corrections
    std::vector<std::vector<void*>> hr;                 // High rate corrections
    std::vector<std::vector<std::vector<void*>>> rsi;   // Regional satellite ionosphere corrections
    std::vector<std::vector<std::vector<void*>>> gri;   // Gridded ionosphere corrections
    void* gvi = nullptr;                                // Global vertical ionosphere correction
    std::vector<void*> grt;                             // Gridded troposphere corrections
    void* rt = nullptr;                                 // Regional troposphere corrections
    void* qix = nullptr;                                // QIX bias corrections
    void* tt = nullptr;                                 // Time tag corrections
} corrections_t;

typedef struct {
    struct NavSysElement {
        int      idx;          // Index
        int      NavSysId;     // Navigation System ID
        int      maxSatID;     // Maximum Satellite ID
        uint64_t SatBitMask;   // Satellite Bit Mask
    } elements[32];            // Array to hold up to 16 elements
    int numGroups;             // Number of groups
    size_t count;              // Current number of elements
} NavSysInfo_t;

// Initalize global metadata and corrections structures
metadata_t    Metadata;
corrections_t Corrections;

// Initialize the global process variable
NavSysInfo_t NavSysLow  = { {}, 0, 0 };
NavSysInfo_t NavSysHigh = { {}, 0, 0 };
static std::vector<NavSysInfo_t> g_lr_groups;   // ZMB011 LR groups (one per ZDB017)

// Add r1, r2, and r3 coordinates to a global unique list
static std::set<std::array<double, 3>> unique_coordinates;


class MakeGrid {
public:
    std::vector<double> lat;
    std::vector<double> lon;
    std::vector<double> hgt;  // Add height vector
    std::vector<std::array<double, 2>> r1_list;
    std::vector<std::array<double, 2>> r2_list;

    /**
     * Method to reconstruct the grid of the grid metadata. The main idea is to go through a chain following a list of baselines
     * and reconstruct a grid of points.
     * Reference: Geo++ State Space Representation Format (SSRZ) / Document version 1.0 / 2020-04-19
     */
    MakeGrid(const std::array<double, 2>& r1,
             const std::array<double, 2>& r2,
             const std::vector<double>& ss,
             const std::vector<double>& ds,
             const std::vector<int>& use_base_flag,
             const std::vector<int>& pos_flag,
             const std:: vector<int>& add_left_flag,
             const std:: vector<int>& add_right_flag,
             const std::vector<double>& heights = std::vector<double>()) {  // Optional height parameter

        // Initialize lat and lon with r1 and r2
        lat.push_back(r1[0]);
        lat.push_back(r2[0]);
        lon.push_back(r1[1]);
        lon.push_back(r2[1]);

        // Initialize heights if provided
        double hgt_value = -1.0;
        if (heights.size() >= 2) {
            hgt.push_back(heights[0]);
            hgt.push_back(heights[1]);
        }

        // Index defining the baseline to use
        int kk = 0;

        // Initialize baseline lists
        r1_list.push_back(r1);
        r2_list.push_back(r2);

        // Process each point
        for (size_t ii = 0; ii < ss.size(); ++ii) {
            // Check if the current baseline should be used or one of the next
            if (use_base_flag[ii] == 0) {
                kk += 1;
            }

            std::array<double, 2> r1_curr = r1_list[kk];
            std::array<double, 2> r2_curr = r2_list[kk];

            // Compute the third point of the triangle
            std::array<double, 2> r3 = compute_triangle(r1_curr, r2_curr,
                                                         ss[ii], ds[ii],
                                                         pos_flag[ii]);

            // Add to lat/lon arrays
            lat.push_back(r3[0]);
            lon.push_back(r3[1]);

            // Add height if provided
            if (heights.size() > ii + 2) {
                hgt.push_back(heights[ii + 2]);
            }

            // Update baseline lists
            add_baseline(r1_curr, r2_curr, r3,
                        add_left_flag[ii],
                        add_right_flag[ii],
                        pos_flag[ii],
                        r1_list, r2_list);

            // Add all points to the set
            for (size_t i = 0; i < lat.size(); ++i) {
                double rounded_lat = std::round(lat[i] * 1e7) / 1e7;
                double rounded_lon = std::round(lon[i] * 1e7) / 1e7;
                hgt_value = (i < hgt.size()) ? hgt[i] : 0.0;
                double rounded_hgt = std::round(hgt_value * 1e7) / 1e7;

                if (!std::isnan(rounded_lat) && !std::isnan(rounded_lon) && !std::isnan(rounded_hgt)) {
                    if (unique_coordinates.find({rounded_lat, rounded_lon, rounded_hgt}) == unique_coordinates.end()) {
                        unique_coordinates.insert({rounded_lat, rounded_lon, rounded_hgt});
                    }
                }
            }

        }
    }
    /**
     * Function to complete the triangle computing r3 given r1 and r2.
     */
    std::array<double, 2> compute_triangle(const std::array<double, 2>& r1,
                                           const std::array<double, 2>& r2,
                                           double ss, double ds, int point_pos) {
        // Calculate distance between r1 and r2
        double dx = r2[0] - r1[0];
        double dy = r2[1] - r1[1];
        double s12 = std::sqrt(dx * dx + dy * dy);

        // Calculate angle from r1 to r2
        double t12 = std::atan2(r2[1] - r1[1], r2[0] - r1[0]);

        // Calculate distances
        double s13 = s12 + ss - ds / 2.0;
        double s23 = s13 + ds;

        // Calculate angle using law of cosines
        double alpha = std::acos((s13 * s13 + s12 * s12 - s23 * s23) /
                                 (2.0 * s13 * s12));

        // Determine direction based on point position
        double t3;
        if (point_pos == 1) {
            t3 = t12 - alpha;
        } else {
            t3 = t12 + alpha;
        }

        // Calculate r3
        std::array<double, 2> r3;
        r3[0] = r1[0] + s13 * std::cos(t3);
        r3[1] = r1[1] + s13 * std::sin(t3);

        return r3;
    }
    /**
     * Function to add a new baseline. The direction of the baseline
     * depends on the point position flag for both the addition
     * on the left and on the right.
     */
    void add_baseline(const std::array<double, 2>& r1,
                     const std::array<double, 2>& r2,
                     const std::array<double, 2>& r3,
                     int add_left, int add_right, int point_pos,
                     std::vector<std::array<double, 2>>& r1_list,
                     std::vector<std:: array<double, 2>>& r2_list) {

        if ((add_left == 1) && (add_right == 0)) {
            if (point_pos == 1) {
                // r3 is on the left of s12 --> s13 has to be used
                r1_list.push_back(r1);
                r2_list.push_back(r3);
            } else {
                // r3 is on the right of s12 --> s23 has to be used
                r1_list.push_back(r2);
                r2_list.push_back(r3);
            }
        }
        else if ((add_left == 0) && (add_right == 1)) {
            if (point_pos == 1) {
                // r3 is on the left of s12 --> s23 has to be used
                r1_list. push_back(r3);
                r2_list.push_back(r2);
            } else {
                // r3 is on the right of s12 --> s13 has to be used
                r1_list.push_back(r3);
                r2_list.push_back(r1);
            }
        }
        else if ((add_left == 1) && (add_right == 1)) {
            if (point_pos == 1) {
                r1_list.push_back(r1);
                r2_list.push_back(r3);
                r1_list.push_back(r3);
                r2_list.push_back(r2);
            } else {
                r1_list. push_back(r2);
                r2_list.push_back(r3);
                r1_list.push_back(r3);
                r2_list.push_back(r1);
            }
        }
    }




    void print_results() const {
        std::cout << std::fixed << std::setprecision(8);

        // Print lat array
        std::cout << "END lat=[";
        for (size_t i = 0; i < lat.size(); ++i) {
            std::cout << lat[i];
            if (i < lat.size() - 1) std::cout << " ";
        }
        std::cout << "]" << std::endl;

        // Print lon array
        std::cout << "lon=[";
        for (size_t i = 0; i < lon.size(); ++i) {
            std::cout << lon[i];
            if (i < lon.size() - 1) std::cout << " ";
        }
        std::cout << "]" << std::endl;

        // Print r1_list
        std::cout << "r1_list=[";
        for (size_t i = 0; i < r1_list.size(); ++i) {
            std::cout << "[" << r1_list[i][0] << ", " << r1_list[i][1] << "]";
            if (i < r1_list.size() - 1) std::cout << ", ";
        }
        std::cout << "]" << std::endl;
        // Print r2_list
        std::cout << "r2_list=[";
        for (size_t i = 0; i < r2_list.size(); ++i) {
            std::cout << "[" << r2_list[i][0] << ", " << r2_list[i][1] << "]";
            if (i < r2_list.size() - 1) std::cout << ", ";
        }
        std:: cout << "]" << std:: endl;


    }
};

void export_to_geojson_3d(const MakeGrid& grid, const std::string& filename) {
    std::ofstream file(filename);
    const double rad_to_deg = 180.0 / M_PI; //# Convert radians to degrees
    //fprintf(stderr, "DBG Exporting 3D GeoJSON to %s PI=%f\n", filename.c_str(),M_PI);
    // lat_deg = [lat * 180 / math.pi for lat in lat_rad]  lon_deg = [lon * 180 / math.pi for lon in lon_rad]


    file << std::fixed << std::setprecision(10);

    file << "{\n";
    file << "  \"type\": \"FeatureCollection\",\n";
    file << "  \"features\": [\n";

    // Add grid points with height
    for (size_t i = 0; i < grid.lat.size(); ++i) {
        double lat = grid. lat[i] * rad_to_deg;
        double lon = grid.lon[i] * rad_to_deg;
        double hgt = (i < grid.hgt.size()) ? grid.hgt[i] : 0.0;  // Use height if available

        file << "    {\n";
        file << "      \"type\":  \"Feature\",\n";
        file << "      \"properties\": {\n";
        file << "        \"type\": \"grid_point\",\n";
        file << "        \"point_id\": " << i << ",\n";
        file << "        \"name\": \"Point " << i << "\",\n";
        file << "        \"height_m\": " << hgt << ",\n";
        file << "        \"lat_rad\": " << grid.lat[i] << ",\n";
        file << "        \"lon_rad\": " << grid.lon[i] << "\n";
        file << "      },\n";
        file << "      \"geometry\": {\n";
        file << "        \"type\": \"Point\",\n";
        file << "        \"coordinates\": [" << lon << ", " << lat << ", " << hgt << "]\n";
        file << "      }\n";
        file << "    }";

        if (i < grid.lat.size() - 1 || grid.r1_list. size() > 0) {
            file << ",";
        }
        file << "\n";
    }

    // Add baselines with height
    for (size_t i = 0; i < grid.r1_list.size(); ++i) {
        double r1_lat = grid.r1_list[i][0] * rad_to_deg;
        double r1_lon = grid. r1_list[i][1] * rad_to_deg;
        double r2_lat = grid. r2_list[i][0] * rad_to_deg;
        double r2_lon = grid.r2_list[i][1] * rad_to_deg;

        // Find heights for r1 and r2 points
        double r1_hgt = 0.0, r2_hgt = 0.0;
        for (size_t j = 0; j < grid.lat.size() && j < grid.hgt.size(); ++j) {
            if (std::abs(grid.lat[j] - grid.r1_list[i][0]) < 1e-9 &&
                std::abs(grid.lon[j] - grid.r1_list[i][1]) < 1e-9) {
                r1_hgt = grid.hgt[j];
            }
            if (std::abs(grid.lat[j] - grid.r2_list[i][0]) < 1e-9 &&
                std::abs(grid.lon[j] - grid.r2_list[i][1]) < 1e-9) {
                r2_hgt = grid.hgt[j];
            }
        }

        file << "    {\n";
        file << "      \"type\": \"Feature\",\n";
        file << "      \"properties\": {\n";
        file << "        \"type\":  \"baseline\",\n";
        file << "        \"baseline_id\": " << i << ",\n";
        file << "        \"name\": \"Baseline " << i << "\"\n";
        file << "      },\n";
        file << "      \"geometry\": {\n";
        file << "        \"type\": \"LineString\",\n";
        file << "        \"coordinates\": [\n";
        file << "          [" << r1_lon << ", " << r1_lat << ", " << r1_hgt << "],\n";
        file << "          [" << r2_lon << ", " << r2_lat << ", " << r2_hgt << "]\n";
        file << "        ]\n";
        file << "      }\n";
        file << "    }";

        if (i < grid.r1_list.size() - 1) {
            file << ",";
        }
        file << "\n";
    }

    file << "  ]\n";
    file << "}\n";

    file.close();
    std::cout << "3D GeoJSON saved to " << filename << std::endl;
}

void export_to_geojson(const MakeGrid& grid, const std::string& filename) {
    std::ofstream file(filename);
    const double rad_to_deg = 180.0 / M_PI;

    file << std::fixed << std::setprecision(10);

    file << "{\n";
    file << "  \"type\": \"FeatureCollection\",\n";
    file << "  \"features\":  [\n";

    // Add grid points
    for (size_t i = 0; i < grid.lat.size(); ++i) {
        double lat = grid. lat[i] * rad_to_deg;
        double lon = grid.lon[i] * rad_to_deg;

        file << "    {\n";
        file << "      \"type\": \"Feature\",\n";
        file << "      \"properties\": {\n";
        file << "        \"type\": \"grid_point\",\n";
        file << "        \"point_id\": " << i << ",\n";
        file << "        \"name\": \"Point " << i << "\",\n";
        file << "        \"lat_rad\": " << grid.lat[i] << ",\n";
        file << "        \"lon_rad\":  " << grid.lon[i] << "\n";
        file << "      },\n";
        file << "      \"geometry\":  {\n";
        file << "        \"type\": \"Point\",\n";
        file << "        \"coordinates\": [" << lon << ", " << lat << "]\n";
        file << "      }\n";
        file << "    }";

        // Add comma if not last point and there are baselines to follow
        if (i < grid. lat.size() - 1 || grid.r1_list.size() > 0) {
            file << ",";
        }
        file << "\n";
    }

    // Add baselines
    for (size_t i = 0; i < grid.r1_list.size(); ++i) {
        double r1_lat = grid.r1_list[i][0] * rad_to_deg;
        double r1_lon = grid.r1_list[i][1] * rad_to_deg;
        double r2_lat = grid. r2_list[i][0] * rad_to_deg;
        double r2_lon = grid.r2_list[i][1] * rad_to_deg;

        file << "    {\n";
        file << "      \"type\":  \"Feature\",\n";
        file << "      \"properties\": {\n";
        file << "        \"type\": \"baseline\",\n";
        file << "        \"baseline_id\": " << i << ",\n";
        file << "        \"name\": \"Baseline " << i << "\"\n";
        file << "      },\n";
        file << "      \"geometry\": {\n";
        file << "        \"type\": \"LineString\",\n";
        file << "        \"coordinates\": [\n";
        file << "          [" << r1_lon << ", " << r1_lat << "],\n";
        file << "          [" << r2_lon << ", " << r2_lat << "]\n";
        file << "        ]\n";
        file << "      }\n";
        file << "    }";

        // Add comma if not last baseline
        if (i < grid.r1_list.size() - 1) {
            file << ",";
        }
        file << "\n";
    }

    file << "  ]\n";
    file << "}\n";

    file.close();
    std::cout << "GeoJSON saved to " << filename << std::endl;
    std::cout << "View online at: https://geojson.io" << std::endl;
}

int CntBitSet(int n, int GridID) {
    bool debug = false;
    int count = 0, BitCnt=-1;
    if (debug) fprintf(stderr, "DBG CntBitSet input=[%s] -> [", std::bitset<16>(n).to_string().c_str());
    while (n) {
        n &= (n - 1); // Clear the least significant set bit
        count++;
        if (debug) fprintf(stderr, "1");
    }
    if (debug) fprintf(stderr, "] -> n=%d\n", count);

    switch (GridID) {
        case  1: BitCnt = 7; break; // IO
        case  2: BitCnt = 7; break; // IO
        case  3: BitCnt = 7; break; // IO
        case  5: BitCnt = 7; break; // IO 7 = 45
        case  9: BitCnt = 7; break; // IO
        case 11: BitCnt = 7; break;// IO
        case  4: BitCnt = 8; break; // 8 IO! // geht nicht! // 5:+177 6:-16
        case  6: BitCnt = 7; break; //6 geht nicht// IO 7 = -38 // 6 -55 // 5 -> 96 bits remaining
        case  7: BitCnt = 7; break; //IO// 10:-116 9:+120
        case  8: BitCnt = 8; break; //geht nicht // 4:+249 5:-32
        case 10: BitCnt = 7; break;// IO!8:-41 9:-17 7:+166
        case 12: BitCnt = 7; break;// IO 4:+214 //5: -229
        case 13: BitCnt = 8; break;// IO 6:-44 5:+224
        case 14: BitCnt = 8; break;// IO6:+78
        default:
            //std::cerr << "Error: zdf105 value out of range (1-14): " << zdf105 << std::endl;
            //zdf302 = -1; // Assign an invalid value to indicate an error
            break;
    }
    if (BitCnt != -1) {
        if (count != BitCnt) {
            if (debug) fprintf(stderr, " OVERRIDE zdf302=%d", BitCnt);
            count = BitCnt;
        }
    }
    if (debug) fprintf(stderr, "\n");
    return count;
}

int dnu_convertToSigned4Bit(int value) {
    // Ensure the value is 4 bits
    value &= 0b111; // Mask to keep only the lower 4 bits
    //int conv = (value << 1)|1, result=0;   // Shift left to make it 4 bits
    //int conv = 0b1000|value,
    int result = 0;   // Shift left to make it 4 bits
    // Extract the bits
    int msb = (value >> 2) & 1; // Extract the MSB (3rd bit)
    int middle = (value >> 1) & 1; // Extract the middle bit (2nd bit)
    int lsb = value & 1; // Extract the LSB (1st bit)
    // Reconstruct the value with swapped MSB and LSB
    int conv = 0b1000|(lsb << 2) | (middle << 1) | msb;
    //result = 16 - conv; // Subtract 16 to get the signed value

    fprintf(stderr, "DBG Convert to signed 4-bit: original=%s -> %s", std::bitset<3>(value).to_string().c_str(), std::bitset<4>(conv).to_string().c_str());
    // Check if the MSB (4th bit) is set
    if (conv & 0b1000) { // MSB is 1, so it's negative
        result = conv - 16; // Subtract 2^4 to get the signed value
    } else {
        result = conv; // MSB is 0, so it's positive
    }
    fprintf(stderr, " -> signed value=%d\n", result);
    return result;
    /* Variant1: 3Bits|1dnu|Npts/chain-2 Bitfield
       Variant2: 3Bits|Npts/chain-2 Bitfield
       Variant3: 3Bits|Npts/chain-1 Bitfield
       Variant4: 4Bits|Npts/chain-1 Bitfield break after Grid1
       Variant5: 4Bits|Npts/chain-2 Bitfield break after Grid1
       Fixed Value for Bitfield auf Basis von npts/chain von Grid 1 für Grid 13 definitv zu kurz (11 vs. )

       Grid  1: 110 8 -> 7 -1  ||8 -> 7 -1  ||9 > -2 ||1100 9 -2 || 9 -2||8->7
       Grid  9: 100 9 -> 7 -2  ||9 -> 7 -2  ||9 > -2 ||1001 8 -1 || 8 -1||9->7
       Grid  5: 101 8 -> 7 -1  ||8 -> 7 -1  ||9 > -2 ||1011 8 -1 ||10 -3||8->7
       Grid 12: 010 8 -> 7 -1  ||8 -> 7 -1  ||8 > -1 ||0100 8 -1 || 9 -2||8->7
       Grid  3: 010 7 -> 7  0  ||7 -> 7  0  ||8 > -1 ||0100 8 -1 || 8 -1||8->7
       Grid 11: 101 7 -> 7  0  ||7 -> 7  0  ||8 > -1 ||1010 8 -1 ||10 -3||7->7
       Grid  7: 001            ||7 -> 7  0  ||8 > -1 ||0010 8 -1 || 7  0||8->7
       Grid 10: 011 7 -> 7  0  ||7 -> 7  0  ||7 >  0 ||0110 7  0 || 7  0||9->7
       Grid 13: 100 7 -> 7  0  ||7 -> 7  0  ||7 >  0 ||1001 6 +1 || 6 +1||7->8
       Grid  8: 101 8 -> 8  0  ||8 -> 8  0  ||9 > -1 ||1011 8  0 || 8  0||8->8
       Grid  6: 110 6 -> 7 +1  ||6 -> 7 +1  ||7 >  0 ||1100 7  0 || 7 +0||7->7
       Grid 14: 101 6 -> 8 +2  ||6 -> 8 +2  ||6 > +2 ||1011 5 +3 || 5 +3||6->8
       Grid  4: 011 5 -> 8 +3  ||5 -> 8 +3  ||5 > +3 ||0111 4 +4 || 4 +4||7->8
        11 -1 +1
        01 0 / +2
        10 -2 -1
        00 -1
        #9 |1|   0011111111001|00011 9->7 -2
        #10|0|0001101110111001|00101 9->7 -2

        0001  #1 |1|    100111111010    |11001 8->7 -1
        0011  #3 |0|    100111111100    |01010 8->7 -1
        0100  #4 |0|     11100001111    |00000 8->7 -1
        0101  #5 |1|      0111101111    |11111 8->7 -1
        0111  #7 |0|  01001110111100    |01011 8->7 -1
        1100 #12 |0|     10011101111    |10110 8->7 -1
        |-----------------^?
        0110  #6 |1|    100111011010    |01101 7->7  0
        1011 #11 |1|0000000100111111    |11110 7->7  0
        1000  #8 |1|    011100011111    |11010 8->8  0
        1101 #13 |1|    001000111111    |00000 7->8 +1
        1110 #14 |1|    011000111100    |10101 6->8 +2
    */
}


/**
 * @brief Decodes a value using prefix coding or simply binary extraction from a vector of bits.
 *
 * @param bits The input vector of bits.
 * @param n0 The initial number of bits to decode.
 * @param db The increment for the number of bits to decode.
 * @param n_max The maximum number of bits to decode (optional, default is 0 for no limit).
 * @return A pair containing the decoded integer value and the unpacked bits as a string.
 */
int fields(std::vector<uint8_t>& bits, int field_type = -1, int n0 = -1, int db = -1, int n_max = 0, bool debug = false) {
    // Define a map for message_type-specific parameters with variable-length tuples
    static const std::map<int, std::vector<int>> field_type_params = {
        {  2, { 2, 1, 5 }}, // ZDF002 SSRZ Message Type Number Indicator
        {  3, { 8, 0    }}, // ZDF003 Metadata Type Number
        {  5, { 2       }}, // ZDF005 SSRZ Metadata IOD (Stream: u2, Spec: PC(2,2,0) - see SPEC_DEVIATIONS.md)
        {  6, { 1       }}, // ZDF006 SSRZ Metadata Announcement Bit
        {  7, { 2, 0    }}, // ZDF007 Satellite Antenna PCV Mode
        { 10, { 5       }}, // ZDF010 Number of SSRZ Low Rate Satellite Groups
        { 11, { 5       }}, // ZDF010 Number of SSRZ High Rate Satellite Groups
        { 12, {16       }}, // ZDF012 SSRZ GNSS ID Bit Mask
        { 13, { 7       }}, // ZDF013 SSRZ Maximum Satellite ID per GNSS and Group
        { 14, { 4       }}, // ZDF014 SSRZ Satellite Group Definition Mode
        { 15, {99       }}, // ZDF015 SSRZ High Rate Satellite Group List Bit Mask (n0 set by ZDF011 / ZDF012)
        { 16, {99       }}, // ZDF016 Satellite Group List Bit Mask (n0 set by ZDF010 / ZDF011)
        { 17, {99       }}, // ZDF017 Satellite Bit Mask per GNSS   (n0 set by ZDF016)
        { 18, {99       }}, // ZDF018 Satellite Bit Mask (n0 tbd by ZDF017 + Table 10.1?)
        { 19, {32       }}, // ZDF019 SSRZ Signal Bit Mask per GNSS
        { 20, { 8, 0    }}, // ZDF020 Metadata Tag / Grid Definition Tag
        { 21, {13       }}, // ZDF021 Size of specific SSRZ Metadata Message Block
        { 24, { 5, 0    }}, // ZDF024 SSRZ Number of Satellite Groups
        { 25, { 8, 0    }}, // ZDF025 SSRZ Grid ID
        { 26, {99       }}, // ZDF026 SSRZ Grid ID Bit Mask, (n0 set by MgridID)
        { 27, { 8, 0    }}, // ZDF027 SSRZ Region ID
        { 28, {99       }}, // ZDF028 SSRZ Region ID Bit Mask (n0 set by MRegionID)
        { 29, {1        }}, // ZDF029 SSRZ Multi-Grid flag
        { 30, {1        }}, // ZDF030 SSRZ Multi-Region flag
        { 31, {8        }}, // ZDF031 Regional Troposphere Residual Mean Value
        { 42, { 2, 1, 5 }}, // ZDF042 Number of SSRZ Rice Blocks
        { 43, { 2, 1, 5 }}, // ZDF043 Default Bin Size Parameter
        { 44, { 2       }}, // ZDF044 Number of components  per SSR parameter type
        { 45, { 2, 0    }}, // ZDF045 Number of SSRZ Signal Rice Blocks
        { 46, { 2, 0    }}, // ZDF046 Default Bin Size Parameter of encoded Signal Bias
        { 62, {10, 0    }}, // ZDF062 Low rate clock C0 default resolution
        { 63, {10, 0    }}, // ZDF063 Low rate clock C1 default resolution
        { 64, {10, 0    }}, // ZDF064 Low rate radial orbit default resolution
        { 65, { 8, 0    }}, // ZDF065 Low rate along-track orbit default resolution
        { 66, { 8, 0    }}, // ZDF066 Low rate cross-track orbit default resolution
        { 67, {10, 0    }}, // ZDF067 Low rate radial velocity default resolution
        { 68, {10, 0    }}, // ZDF068 Low rate along-track velocity default resolution
        { 69, {10, 0    }}, // ZDF069 Low rate cross-track velocity default resolution
        { 70, {11, 0    }}, // ZDF070 Code bias default resolution
        { 71, { 5, 0    }}, // ZDF071 Phase bias cycle range
        { 72, { 5, 0    }}, // ZDF072 Phase bias bitfield length
        { 73, { 5, 0    }}, // ZDF073 Maximum number of continuity/overflow bits
        { 74, { 4, 0    }}, // ZDF074 Satellite-dependent global iono default resolution
        { 81, { 4, 0    }}, // ZDF081 Global VTEC default resolution (x 0.001 TECU)
        { 82, { 8, 0    }}, // ZDF082 Global VTEC default resolution (x 1e-5 TECU)
        {114, {32       }}, // ZDF114 Integer model parameter
        {115, {32       }}, // ZDF115 Float model parameter
        {129, { 2, 1    }}, // ZDF129 SSRZ encoder type (PC(2,1))
        {130, { 2, 0    }}, // ZDF130 Number of ionospheric layers (value + 1)
        {131, {10, 0    }}, // ZDF131 Height of ionospheric layer [km]
        {132, { 6, 0    }}, // ZDF132 Spherical harmonics degree
        {133, { 6, 0    }}, // ZDF133 Spherical harmonics order
        {134, { 1       }}, // ZDF134 Satellite-dependent global iono correction flag
        { 46, { 2, 0    }}, // ZDF046 Default Bin Size Parameter of encoded Signal Bias
        { 47, { 99      }}, // ZDF047 SSRZ Parameter List Bit Mask (n0 set by context)
        { 48, { 3       }}, // ZDF048 SSRZ IOD of Broadcast Ephemeris
        { 50, {10, 0, 0 }}, // ZDF050 SSRZ 15 minutes time tag
        { 51, {12       }}, // ZDF051 GPS week number
        { 52, {20       }}, // ZDF052 GPS epoch time
        { 53, { 6       }}, // ZDF053 Length of SSR Update Interval [s]
        { 54, { 6       }}, // ZDF054 SSR Offset Interval [s]
        { 56, { 6, 0    }}, // ZDF056 Length of SSR update interval (T_update = value+1)
        { 57, { 6, 0    }}, // ZDF057 SSR update interval offset
        { 58, { 3, 0    }}, // ZDF058 Number of update/offset blocks (N_tb = value+1)
        { 60, {10, 0    }}, // ZDF060 High rate clock default resolution (x 1e-4 m)
        { 61, {10, 0    }}, // ZDF061 High rate orbit default resolution (x 1e-4 m)
        { 55, { 5       }}, // ZDF055 Number of satellite-dependent timing blocks (N = value+1)
        { 75, { 4, 0    }}, // ZDF075 Gridded iono default resolution (x 0.001 TECU)
        { 91, { 4, 0    }}, // ZDF091 Number of Grids
        { 92, { 2, 0    }}, // ZDF092 Order indicator of the grid point
        { 93, { 8       }}, // ZDF093 Intenger part of the coordinate resolution
        { 94, { 4, 0    }}, // ZDF094 Number of Chains
        { 95, { 5, 0    }}, // ZDF095 Number of Grid Points per Chain
        { 96, { 4, 0    }}, // ZDF096 Grid Bin Size Parameter
        { 76, { 8, 0    }}, // ZDF076 Tropo Scale Factor Resolution (x1e-5)
        {110, { 8       }}, // ZDF110 Model ID
        {111, { 8       }}, // ZDF111 Model Version
        {112, { 8       }}, // ZDF112 Number of Integer Model Parameters
        {113, { 8       }}, // ZDF113 Number of Float Model Parameters
        { 97, { 1       }}, // ZDF097 Use Baseline Flag
        { 98, { 1       }}, // ZDF098 Point Position Flag
        { 99, { 1       }}, // ZDF099 Add Baseline Left Flag
        {100, { 1       }}, // ZDF100 Add Baseline Right Flag
        {101, { 1       }}, // ZDF101 Height Flag
        {102, { 5, 0    }}, // ZDF102 Grid Point Height Resolution
        {103, { 1       }}, // ZDF103 Gridded Data Predictor Points Flag
        {104, { 2, 0    }}, // ZDF104 Predictor Point Indicator
        {105, { 4, 0    }}, // ZDF105 Grid ID
        {106, { 3       }}, // ZDF106 Grid IOD
        {107, {16       }}, // ZDF107 Troposphere Basic Component Bit Mask
        {108, {1        }}, // ZDF108 Separated Compressed Coeffizient Blocks per Height Order Flag
        {250, { 5, 0    }}, // ZDF250 Years since 2023
        {251, { 4       }}, // ZDF251 Month
        {252, {-4       }}, // ZDF252 Leap seconds until change +/-7
        {254, {-2       }}, // ZDF254 Leap second change        +/-1{ 16, {99       }}, // ZDF016 Satellite Group List Bit Mask (n0 set by ZDF010 / ZDF011)
        {309, { 4, 0    }}, // ZDF309 SSRZ Broadcast Ephemeris IOD (n0 set by ZDF199 or SSRZBE IOD Tag fields of ZDF201-ZDF216)
        {230, { 2, 1    }}, // ZDF230 SSRZ Time Tag Definition
        {231, { 7       }}, // ZDF231 SSRZ 1hour - 30seconds Time Tag
        {232, {10       }}, // ZDF232 SSRZ 1hour - 5seconds Time Tag
        {233, {12       }}, // ZDF233 SSRZ 1hour - 1second Time Tag
        {234, {17       }}, // ZDF234 SSRZ 1day - 1second Time Tag
        {301, { 2, 0    }}, // ZDF301 SSRZ Rice Scale Factor Indicator (PC(2,0), Python-konform)
        {302, { 2, 1, 0 }}, // ZDF302 SSRZ Rice Bin Size Indicator (stream: PC(2,1,0))
        {303, { 1       }}, // ZDF303 Sign Bit
        {304, { 1, 0    }}, // ZDF304 Rice Quotient
        {305, {99       }}, // ZDF305 Rice Remainder
        {315, {1        }}, // ZDF315 SSRZ Predictor Flag
        {320, { 1       }}, // ZDF320 SSRZ QIX metadata flag
        {330, { 1       }}, // ZDF330 Ionospheric Grid Point Latitude Index
        {331, { 3, 1, 0 }}, // ZDF331 Ionospheric Grid Point Longitude Index
        {340, { 3       }}, // ZDF340 SSRZ Stream ID Message Version *NOTE* +1 to value
        {341, { 8, 0    }}, // ZDF341 SSRZ Stream Identification Message Block Size
        {342, { 8, 0    }}, // ZDF342 SSRZ Stream Identification Message Block Tag
        {343, { 8, 0    }}, // ZDF343 SSRZ Provider ID
        {344, { 8, 0    }}, // ZDF344 SSRZ Stream ID

    };

    // Override n0, db, n_max based on message_type if it exists in the map
    if (n0 == 0) return 0; // Special case: if n0 is explicitly set to 0, return 0 immediately
    if (field_type_params.find(field_type) != field_type_params.end()) {
        const auto& params = field_type_params.at(field_type);
        if (params.size() > 0 && n0 == -1) n0 = params[0];
        if (params.size() > 1) db = params[1];
        if (params.size() > 2) n_max = params.size() > 2 ? params[2] : 0;
    }
    bool is_signed  = (n0 < 0); // If n0 is negative, interpret the value as signed
    int delta       = std::abs(n0);
    // if (field_type == 305) fprintf(stderr, "DBG: Field Type: %d, Initial Bits (n0): %d\n", field_type, n0);
    int bits_to_add = delta;
    long long int_val = 0;
    size_t index    = 0;
    std::string unpacked_bits;
    std::string fail(delta, '1');
    std::string test_to_check;

    while (index + bits_to_add <= bits.size()) {
        test_to_check.clear();
        for (int i = 0; i < bits_to_add; ++i) {
            test_to_check += std::to_string(bits[index + i]);
        }

        unpacked_bits += test_to_check;  // Append the current bits to unpacked_bits
        int_val += std::stoll(test_to_check.substr(test_to_check.size() - delta), nullptr, 2);

        if (test_to_check.substr(test_to_check.size() - delta) != fail || db == -1) break; // Exit if within first n0 bits or db is -1

        index += bits_to_add;
        if (n_max == 0 || delta < n_max) {
            delta += db;
        }
        bits_to_add = delta;
        fail = std::string(delta, '1');
    }

    // Remove the processed bits from the input vector
    if (field_type != 0) {
        size_t n_erase = std::min(bits.size(), (size_t)(index + bits_to_add));
        bits.erase(bits.begin(), bits.begin() + n_erase);
    }

    // If the value is signed and the most significant bit is set, adjust for two's complement
    if (is_signed && (int_val & (1LL << (delta - 1)))) { // bits_to_extract
        int_val -= (1LL << delta);
    }
    //if (field_type == 303) int_val = (int_val == 0) ? 1 : -1; // ZDF303 Sign Bit special processing
    if (field_type == 303) int_val = (int_val == 1) ? -1 : 1; // ZDF303 Sign Bit special processing

    // Define a map for field_type-specific offsets
    static const std::map<int, int> field_type_offsets = {
        { 25,  1}, // ZDF025 SSRZ Grid ID +1
        { 27,  1}, // ZDF027 SSRZ Region ID +1
        { 94,  1}, // ZDF094 Number of Chains +1
        { 95,  1}, // ZDF095 Number of Grid Points per Chain +1
        {105,  1}, // ZDF105 Grid ID +1
        {251,  1}, // ZDF251 Month +1
        {252, 18}, // ZDF252 Leap seconds until change +18
        {340,  1}  // ZDF340 SSRZ Stream ID Message Version +1
    };

    // Apply the offset if the field_type exists in the map
    if (field_type_offsets.find(field_type) != field_type_offsets.end()) {
        int offset = field_type_offsets.at(field_type);
        int_val += offset; // fprintf(stderr, "DBG: Offset applied for ZDF%03d: %d (new value: %d)\n", field_type, offset, int_val);
    }

    // Define a whitelist of field_types that should not be printed
    static const std::set<int> whitelist = {2, 250, 251, 252, 254, 11, 12, 13, 14, 20, 230, 51, 52, 10, 91, 92, 93, 104,105, 106,
                                            303, 304, 305, 94, 95, 96, 97,98,99,100,101,102,301,302,0, 50, 103};

    // Check if the field_type is not in the whitelist before printing
    if (whitelist.find(field_type) == whitelist.end() || debug == true) {
        if (db != -1 ) {
            fprintf(stderr, "DBG: ZDF%03d=%lld PC(%d,%d,%d)->%s\n", field_type, int_val, n0, db, n_max, unpacked_bits.c_str());
        } else {
            fprintf(stderr, "DBG: ZDF%03d=%lld bit(%d)->%s\n", field_type, int_val, std::abs(n0), unpacked_bits.c_str());
        }
    }
    return int_val; //std::make_pair(int_val, unpacked_bits);
}


/* ZDB001 Rice-encoded integer value
   The Rice-encoded integer value (block) allows the decoding of the integer value
   𝑚 = 𝑠(2^𝑝 𝑞 + 𝑟) */
int_fast64_t ZDB001(std::vector<uint8_t>& bits, size_t binsize_p, bool dbug = false) {
    int_fast64_t int_val;
    auto zdf303 = fields(bits, 303, -1, -1, -1, dbug);            // Symbol s - Sign Bit
    auto zdf304 = fields(bits, 304, -1, -1, -1, dbug);            // Symbol q - Rice Quotient
    auto zdf305 = fields(bits, 305, binsize_p, -1, -1, dbug);     // Symbol r - Rice Remainder

    if ((zdf303 == -1) && ((std::pow(2.0, binsize_p) * zdf304 + zdf305) == 0)) {
        if (dbug) fprintf(stderr, "ZDB001: Special case detected, returning NaN equivalent.\n");
        return std::numeric_limits<int_fast64_t>::min(); // Use a special value to represent NaN
    }

    // Might be interpreted incorrectly?
    int_val = zdf303 * ((1LL << binsize_p) * zdf304 + zdf305);
    if (dbug) fprintf(stderr, "ZDB001 p=%ld m=s*(2^p*q+r)=%d*(%llu*%u+%u)=%ld\n", binsize_p, zdf303, 1LL << binsize_p, zdf304, zdf305, int_val);
    return int_val;
}

/* ZDB062 SSRZ Global VTEC Rice-encoded integer value (Table 7.41).
   Bit order differs from ZDB001: quotient q, sign s, remainder r. */
int_fast64_t ZDB062(std::vector<uint8_t>& bits, int binsize_p, bool dbug = false)
{
    if (binsize_p < 0) binsize_p = 0;
    if (binsize_p > 30) binsize_p = 30;
    int_fast64_t q = fields(bits, 304, -1, -1, -1, dbug);   // ZDF304 quotient (unary)
    int s          = fields(bits, 303, -1, -1, -1, dbug);   // ZDF303 sign (+1/-1)
    int_fast64_t r = fields(bits, 305, binsize_p, -1, -1, dbug); // ZDF305 remainder

    int_fast64_t mag = (1LL << binsize_p) * q + r;
    if (s < 0 && mag == 0) return std::numeric_limits<int_fast64_t>::min();
    int_fast64_t v = s * mag;
    if (dbug) fprintf(stderr, "ZDB062 p=%d m=s*(2^p*q+r)=%d*(%lld*%lld+%lld)=%lld\n",
                      binsize_p, s, (long long)(1LL << binsize_p), (long long)q,
                      (long long)r, (long long)v);
    return v;
}

/* Decodes Satellite Group Definition blocks (ZDB017).
 *
 * This function processes the input bitstream to extract information about active navigation systems,
 * their maximum satellite IDs, and satellite bit masks. It supports different decoding modes such as
 * list mode and GNSS mode, and returns a structured representation of the navigation system information.
 *
 * @param block_type The type of block to decode. Currently supports block type 17 for Satellite Group Definition.
 * @param bits A reference to a vector of bytes representing the input bitstream.
 * @param parameter1 An optional parameter with a default value of -1 (currently unused).
 *
 * @return NavSysInfo_t A structure containing the decoded navigation system information, including:
 *         - Index of the navigation system.
 *         - GNSS ID.
 *         - Maximum satellite ID.
 *         - Satellite bit mask.
 *
 * @note The function assumes that the input bitstream is formatted correctly and contains the necessary fields.
 *       It uses helper functions like `fields()` to extract specific fields from the bitstream.
 *
 * @warning Ensure that the input bitstream is valid and that the block type is supported to avoid undefined behavior.
 */
 /* Unfortunately, C++ does not support dynamic typedefs or dynamically changing return types for functions.
// However, you can use `std::variant` to achieve a similar effect by allowing a function to return multiple types.

#include <variant>

using dynt = std::variant<bool, int>;

dynt test(int a) {
    if (a == 1) return true;
    if (a == 2) return 12;
    return {}; // Default case (empty variant)
}*/

//#include <variant>
//using DynType_t = std::variant<NavSysInfo_t>;
//#include <boost/variant.hpp>
//using DynType_t = boost::variant<NavSysInfo_t>;

NavSysInfo_t ZDB017(std::vector<uint8_t>& bits, int parameter1 = -1) {
    // ZDB017 Decode Satellite Group Definition block
    std::vector<int> active_gnss_indices;
    int idx = 0;
    auto zdf012 = fields(bits, 12);                              // ZDF012 SSRZ GNSS ID Bit Mask, ascending order of SSRZ GNSS IDs in Table 10.1.

    // Identify and count active navigation systems
    int n_systems = std::bitset<16>(zdf012).count();             // Size of GNSS systems in the group -> Table 10.1
    std::vector<std::tuple<int, int, int, uint64_t>> NavSysInfo; // Tuple to store Idx, NavSysID, MaxSatID, and Satellite Bit Mask
    for (int bit = 15; bit >= 0; --bit) {
        if (zdf012 & (1 << bit)) {
            int M_GNSS_G = fields(bits, 13);                     // ZDF013 SSRZ Maximum Satellite ID per GNSS and Group
            uint64_t SatBitMask = 0;
            NavSysInfo.emplace_back(idx++, 16 - bit, M_GNSS_G, SatBitMask);
        }
    }

    int zdf014 = fields(bits, 14); // ZDF014 SSRZ Satellite Group Definition Mode
    if (zdf014 == 0) {          // list mode - Groups are defined according to Satellite Group List Bit Mask per GNSS (ZDF015)
        /* ZDF015: one bit per satellite (maxSatID bits per GNSS). Without this
           the following metadata blocks would be parsed at the wrong position. */
        for (size_t i = 0; i < NavSysInfo.size(); i++) {
            int max_id = std::get<2>(NavSysInfo[i]);
            for (int k = 0; k < max_id; k++) {
                (void)fields(bits, -1, 1, -1);              // ZDF015
            }
        }
    } else if (zdf014 == 6) {   // 6: GNSS mode - set all satellites from the lowest to the maximum satellite number indicated by ZDF013
        //fprintf(stderr, "DBG: Decoding in GNSS mode\n");
        for (int i = 0; i < n_systems; ++i) {
            int      bit_count  = std::get<2>(NavSysInfo[i]);
            uint64_t SatBitMask = (1ULL << bit_count) - 1;
            std::get<3>(NavSysInfo[i]) = SatBitMask;
            // fprintf(stderr, "DBG: %d -> Satellite Bit Mask[%d]=%lu (Binary: %s)\n", bit_count, i, SatBitMask, std::bitset<64>(SatBitMask).to_string().c_str());
        }
    }
    // Store the NavSysInfo into the global NavSys structure
    NavSysInfo_t navSysInfoStruct = { {}, 0 };
    for (const auto& nav_sys : NavSysInfo) {
        if (navSysInfoStruct.count < 16) { // Ensure we don't exceed the array size
            navSysInfoStruct.elements[navSysInfoStruct.count++] = {
                std::get<0>(nav_sys), std::get<1>(nav_sys), std::get<2>(nav_sys), std::get<3>(nav_sys)
            };
        }
    }
    return navSysInfoStruct;
}

/**
 * @brief Updates the global NavSysLow or NavSysHigh structure with new navigation system information.
 *
 * This function takes a boolean flag to determine whether to update the low-rate or high-rate navigation
 * system information. It processes the provided NavSysInfo_t structure and updates existing entries or adds
 * new entries as necessary. The function also prints the updated contents for debugging purposes.
 *
 * @param isLow A boolean flag indicating whether to update the low-rate (true) or high-rate (false) navigation system.
 * @param navSysInfo A reference to the NavSysInfo_t structure containing new navigation system information.
 * @param numGroups An integer representing the number of groups associated with the navigation systems.
 */
void updateNavSysInfo(bool isLow, const NavSysInfo_t& navSysInfo, int numGroups) {
    NavSysInfo_t& targetNavSys = isLow ? NavSysLow : NavSysHigh;

    for (size_t i = 0; i < navSysInfo.count; ++i) {
        const auto& newElement = navSysInfo.elements[i];
        bool found = false;

        // Check if the NavSysID already exists in the target structure
        for (size_t j = 0; j < targetNavSys.count; ++j) {
            if (targetNavSys.elements[j].NavSysId == newElement.NavSysId) {
                // Update the existing element
                targetNavSys.elements[j] = newElement;
                targetNavSys.numGroups = numGroups;
                found = true;
                break;
            }
        }

        // If NavSysID does not exist, add a new element
        if (!found && targetNavSys.count < 32) { // Ensure we don't exceed the array size
            targetNavSys.elements[targetNavSys.count++] = newElement;
            targetNavSys.numGroups = numGroups;
        }
    }

    // For debugging: print the contents of the updated structure
    /* for (size_t i = 0; i < targetNavSys.count; ++i) {
        const auto& [Idx, NavSysID, MaxSatID, SatBitMask] = targetNavSys.elements[i];
        fprintf(stderr, "DBG: %s Element %zu -> Idx: %d, NavSysID: %d, MaxSatID: %d, SatBitMask: %lu (Binary: %s)\n",
                isLow ? "NavSysLow" : "NavSysHigh", i, Idx, NavSysID, MaxSatID, SatBitMask,
                std::bitset<64>(SatBitMask).to_string().c_str());
    }*/
}

/* Metadata Message Block Decoder */
void ZMB(int block_type, std::vector<uint8_t>& bits, int parameter1 = -1) {
    if (block_type == 11) {               // ZMB011 Decode Satellite Group Definition block
        int zdf020 = parameter1;          // \> ZDF020 SSRZ Satellite Group Definition Mode
        if (zdf020 == 1 || zdf020 == 2) {
            std::cout << "ZMB011: Decoded Satellite Group Definition block with zdf020=" << zdf020 << std::endl;
            auto zdf010 = fields(bits, 10); // ZDF010 Number of SSRZ Low Rate Satellite Groups
            int N_G_LR = zdf010 + (zdf020 != 1 ? 1 : 0);
            g_lr_groups.clear();
            for (int i = 0; i < N_G_LR; ++i) {
                auto navSysInfo = ZDB017(bits);
                updateNavSysInfo(true, navSysInfo, N_G_LR);
                g_lr_groups.push_back(navSysInfo);
            }
            auto zdf011 = fields(bits, 11); // ZDF011 Number of SSRZ High Rate Satellite Groups
            int N_G_HR = zdf011 + (zdf020 != 1 ? 1 : 0);
            for (int i = 0; i < N_G_HR; ++i) {
                auto navSysInfo = ZDB017(bits);
                updateNavSysInfo(false, navSysInfo, N_G_HR);
            }
        }
    }
}

/* ZM011 */
// ---------------------------------------------------------------------------
// ZMB012 / ZMB004: SSRZ Gridded Troposphere Correction metadata
// ---------------------------------------------------------------------------
struct tropo_meta_t {
    bool valid = false;
    std::vector<char>   comps;   // 'd' dry, 'w' wet, 't' total
    std::vector<double> res;     // ZDF076 * 1e-5 [m]
    std::vector<int>    p0;      // ZDF043 default bin size parameter
};
static tropo_meta_t g_tropo_meta;
static std::map<int, std::vector<int>> g_grid_chains;  // grid ID -> n_pts per chain

struct iono_meta_t {
    bool   valid = false;
    double res = 0.0;        // ZDF075 * 0.001 TECU
    int    p0 = 0;           // ZDF043 default bin size parameter
    int    n_lr_groups = 0;  // NG(LR) from ZMB011 / ZMB003-1
};
static iono_meta_t g_iono_meta;

/* ZMB006: metadata for the global VTEC spherical harmonics (ZM006). */
#define SSRZ_VTEC_MAXLAYERS 4
struct vtec_meta_layer_t {
    double hgt_km = 0.0;     // ZDF131 / ZDB060 float parameter
    int    n_deg  = 0;       // ZDF132 / ZDB060 integer parameter
    int    m_ord  = 0;       // ZDF133 / ZDB060 integer parameter
};
struct vtec_meta_t {
    bool   valid = false;
    int    tag = 0;          // ZDF020 (2, 3 or 4)
    int    enc_type = 0;     // ZDF129 (0 = raw, 1 = Rice)
    int    udint = 0;        // ZDF053 / ZDF056 update interval [s]
    double res = 0.0;        // ZDF081 * 1e-3 or ZDF082 * 1e-5 [TECU]
    int    n_vtec = 0;       // total number of coefficients
    int    n_layers = 0;
    vtec_meta_layer_t layer[SSRZ_VTEC_MAXLAYERS];
};
static vtec_meta_t g_vtec_meta;

static long g_lr_sv_count = 0;  // number of satellites in the valid ZM002 list
static int  g_lr_tag = 0;       // ZDF020 tag of the last ZMB002 (1 or 2)
static std::vector<int> g_lr_sv_ids; // satellites from ZDF018 (gnss*1000 + prn)

static void skip_bits(std::vector<uint8_t>& bits, size_t n)
{
    size_t k = std::min(bits.size(), n);
    bits.erase(bits.begin(), bits.begin() + k);
}

/* ZDB018 SSRZ Timing Block (Table 7.16): ZDF053 + ZDF054 */
static std::pair<int, int> read_zdb018(std::vector<uint8_t>& bits)
{
    int ui  = fields(bits, 53);                // length of SSR update interval [s]
    int off = fields(bits, 54);                // offset of SSR update interval [s]
    return std::make_pair(ui, off);
}

/* Python helper compute_order_list(): number of combined order m+l blocks. */
static int compute_order_list(int n_coeff)
{
    int nmax = (int)std::lround(n_coeff / 2.0);
    int kk = 0, cnt = 0;
    for (int mm = 0; mm < nmax; mm++) {
        kk += 1;
        if (kk + nmax <= n_coeff) {
            for (int ll = 0; ll < nmax; ll++) { kk += 1; cnt++; }
        }
    }
    return cnt;
}

static int32_t read_s32(std::vector<uint8_t>& bits)
{
    uint32_t v = 0;
    for (int i = 0; i < 32; i++) v = (v << 1) | (uint32_t)fields(bits, -1, 1, -1);
    return (int32_t)v;
}

static float read_f32(std::vector<uint8_t>& bits)
{
    uint32_t v = 0;
    for (int i = 0; i < 32; i++) v = (v << 1) | (uint32_t)fields(bits, -1, 1, -1);
    float f = 0.0f;
    std::memcpy(&f, &v, sizeof(f));
    return f;
}

struct zdb060_t {
    int n_int = 0;
    int32_t int0 = 0;
    std::vector<int32_t> int_mp;               // all ZDF114 values
    int n_flt = 0;
    float flt0 = 0.0f;
    std::vector<float> flt_mp;                 // all ZDF115 values
};

/* ZDB060 SSRZ Model Parameters Block (Table 15.1) with decoded values
   (ZDF114 int32, ZDF115 float32). */
static zdb060_t read_zdb060(std::vector<uint8_t>& bits)
{
    zdb060_t r;
    fields(bits, 110);                         // model ID
    fields(bits, 111);                         // model version
    r.n_int = fields(bits, 112);               // number of integer parameters
    for (int i = 0; i < r.n_int; i++) {
        int32_t v = read_s32(bits);            // ZDF114
        r.int_mp.push_back(v);
        if (i == 0) r.int0 = v;
    }
    r.n_flt = fields(bits, 113);               // number of float parameters
    for (int i = 0; i < r.n_flt; i++) {
        float v = read_f32(bits);              // ZDF115
        r.flt_mp.push_back(v);
        if (i == 0) r.flt0 = v;
    }
    return r;
}

/* forward declaration: defined below, used by read_zmb002() */
static void read_zdb023(std::vector<uint8_t>& bits, int nb_model,
                        std::vector<std::vector<int>>& orders,
                        std::vector<int>& bins);

/* Shared tail of ZMB004-2/-3: ZDF107 mask followed by ZDF076/ZDF043 per
   transmitted component (dry=bit0, wet=bit1, total=bit2). */
static void read_zmb004_components(std::vector<uint8_t>& bits)
{
    int mask = fields(bits, 107);              // ZDF107 component bit mask (16 bit)
    g_tropo_meta = tropo_meta_t{};
    static const char names[3] = {'d', 'w', 't'};
    for (int c = 0; c < 3; c++) {
        if (!((mask >> (15 - c)) & 1)) continue;   // ZDF107 is MSB-first: bit 0 = first bit sent
        int res_raw = fields(bits, 76);        // ZDF076 scale factor resolution
        int p0_val  = fields(bits, 43);        // ZDF043 default bin size parameter p
        g_tropo_meta.comps.push_back(names[c]);
        g_tropo_meta.res.push_back(res_raw * 1e-5);
        g_tropo_meta.p0.push_back(p0_val);
    }
    g_tropo_meta.valid = true;
    fprintf(stderr, "ZMB004 mask=0x%04x components=%zu", mask, g_tropo_meta.comps.size());
    for (size_t i = 0; i < g_tropo_meta.comps.size(); i++)
        fprintf(stderr, " %c(res=%.5f m,p0=%d)", g_tropo_meta.comps[i],
                g_tropo_meta.res[i], g_tropo_meta.p0[i]);
    fprintf(stderr, "\n");
}

/* ZDB044 SSRZ Grid-related Timing Parameters (Table 7.34):
   ZDF025 (max grid ID), ZDF058 (number of blocks), then per block ZDB043 =
   ZDB040 (ZDF056/ZDF057) + ZDF026 grid ID bit mask (max_gr_id bits). */
static void read_zdb044(std::vector<uint8_t>& bits)
{
    int max_gr_id = fields(bits, 25);          // ZDF025 (fields() applies +1)
    int n_tb = fields(bits, 58) + 1;           // ZDF058 -> N_tb = value + 1
    for (int i = 0; i < n_tb; i++) {
        fields(bits, 56);                      // ZDF056 update interval length
        fields(bits, 57);                      // ZDF057 update interval offset
        skip_bits(bits, (size_t)std::max(0, max_gr_id)); // ZDF026 grid ID bit mask
    }
}

/* ZMB003-1 SSRZ Gridded Ionosphere Correction Metadata, tag 1 (Table 9.10):
   ZDF010 (NG(LR)-1), ZDF055 (NTiming-1), NTiming x ZDB019
   (= ZDB018 + ZDF016 satellite group mask of NG(LR) bits), ZDF075, ZDF043. */
static void read_zmb003_1(std::vector<uint8_t>& bits)
{
    int n_lr = fields(bits, 10) + 1;           // ZDF010 -> NG(LR)
    int n_timing = fields(bits, 55) + 1;       // ZDF055 -> NTiming
    for (int i = 0; i < n_timing; i++) {
        read_zdb018(bits);                     // ZDB018 timing block (12 bit)
        skip_bits(bits, (size_t)std::max(0, n_lr)); // ZDF016 satellite group mask
    }
    int res_raw = fields(bits, 75);            // ZDF075 resolution
    int p0_val  = fields(bits, 43);            // ZDF043 bin size
    g_iono_meta = iono_meta_t{};
    g_iono_meta.res = res_raw * 0.001;
    g_iono_meta.p0 = p0_val;
    g_iono_meta.n_lr_groups = n_lr;
    g_iono_meta.valid = true;
    fprintf(stderr, "ZMB003-1 n_lr=%d n_timing=%d res=%.3f TECU p0=%d\n",
            n_lr, n_timing, g_iono_meta.res, g_iono_meta.p0);
}

/* ZMB003-2 SSRZ Gridded Ionosphere Correction Metadata, tag 2 (Table 9.11):
   ZDB044 (grid-related timing), ZDF075, ZDF043. */
static void read_zmb003_2(std::vector<uint8_t>& bits)
{
    read_zdb044(bits);                         // ZDB044 grid-related timing
    int res_raw = fields(bits, 75);            // ZDF075 resolution
    int p0_val  = fields(bits, 43);            // ZDF043 bin size
    g_iono_meta = iono_meta_t{};
    g_iono_meta.res = res_raw * 0.001;
    g_iono_meta.p0 = p0_val;
    g_iono_meta.n_lr_groups = NavSysLow.numGroups;
    g_iono_meta.valid = true;
    fprintf(stderr, "ZMB003-2 res=%.3f TECU p0=%d n_lr_groups=%d\n",
            g_iono_meta.res, g_iono_meta.p0, g_iono_meta.n_lr_groups);
}

/* ---------------------------------------------------------------------------
 * Tabelle 10.3: SSRZ-Signalindex -> RINEX-3-Code (Index = Bit im ZDF019-Maske)
 * ------------------------------------------------------------------------- */
static const char* const r3_code[7][32] = {
    /* G (GPS) */
    {"1C","1P","1W","","","2C","2D","2S","2L","2X","2P","2W","","","5I","5Q",
     "5X","1S","1L","1X","","","","","","","","","","","",""},
    /* R (GLONASS) */
    {"1C","1P","2C","2P","4A","4B","4X","6A","6B","6X","3I","3Q","3X","","","",
     "","","","","","","","","","","","","","","",""},
    /* E (Galileo) */
    {"1A","1B","1C","1X","1Z","5I","5Q","5X","7I","7Q","7X","8I","8Q","8X","6A","6B",
     "6C","6X","6Z","","","","","","","","","","","","",""},
    /* J (QZSS) */
    {"1C","1S","1L","2S","2L","2X","5I","5Q","5X","6S","6L","6X","1X","","","",
     "","","","","","","","","","","","","","","",""},
    /* S (SBAS) */
    {"1C","5I","5Q","5X","","","","","","","","","","","","",
     "","","","","","","","","","","","","","","",""},
    /* C (BDS) */
    {"2I","2Q","2X","6I","6Q","6X","7I","7Q","7X","1D","1P","1X","1A","1N","5D","5P",
     "5X","7D","7P","7Z","8D","8P","8X","","","","","","","","",""},
    /* I (NavIC) */
    {"","","","","","","","","","","","","","","","",
     "","","","","","","","","","","","","","","",""}
};

static const char* r3_signal_name(int gnss_id, int bit)
{
    int idx = gnss_id - 1;                 // Table 10.1: 1..7
    if (idx < 0 || idx >= 7 || bit < 0 || bit >= 32) return "";
    return r3_code[idx][bit];
}
struct rice_block_def_t {
    int gnss_mask = 0;          // ZDF012, bit (16 - NavSysId) set = GNSS present
    std::vector<int> bins;      // ZDF043 per parameter
};
struct hr_meta_t {
    bool valid = false;
    int  n_ghr = 0;
    int  n_clk_rb = 0;
    double clk_res = 0.0;       // ZDF060 * 1e-4 m
    std::vector<rice_block_def_t> rb_clk;
    int  orb_p = 0;             // ZDF044 (0 or 1)
    double rad_res = 0.0;       // ZDF061 * 1e-4 m
    int  n_orb_rb = 0;
    std::vector<rice_block_def_t> rb_orb;
};
static hr_meta_t g_hr_meta;

/* ZDB021 SSRZ Satellite Parameter Rice Block Definition (Table 7.19):
   ZDF012 GNSS ID bit mask + ZDF043 per transmitted parameter. */
static rice_block_def_t read_zdb021(std::vector<uint8_t>& bits, int n_par)
{
    rice_block_def_t rb;
    rb.gnss_mask = fields(bits, 12);                 // ZDF012 (16 bit)
    for (int i = 0; i < n_par; i++) {
        rb.bins.push_back(fields(bits, 43));         // ZDF043
    }
    return rb;
}

/* ---------------------------------------------------------------------------
 * NTRIP-Server (Port 5003): verteilt die erzeugten RTCM3-Frames live
 * ------------------------------------------------------------------------- */
static int g_ntrip_port = 5003;
static int g_gps_tow = -1;      // ZM009 ZDF052 (GPS-Sekunden der Woche)
static std::vector<int> g_clients;
static std::vector<std::vector<uint8_t>> g_recent;   /* letzte Frames fuer neue Clients */
static std::mutex g_cli_mtx;
static std::atomic<bool> g_srv_stop{false};
static std::thread g_srv_thread;

static void ntrip_server_thread()
{
    int srv = socket(AF_INET, SOCK_STREAM, 0);
    if (srv < 0) return;
    int opt = 1;
    setsockopt(srv, SOL_SOCKET, SO_REUSEADDR, &opt, sizeof opt);
    sockaddr_in a{};
    a.sin_family = AF_INET;
    a.sin_addr.s_addr = INADDR_ANY;
    a.sin_port = htons((uint16_t)g_ntrip_port);
    if (bind(srv, (sockaddr*)&a, sizeof a) < 0) { close(srv); return; }
    listen(srv, 4);
    while (!g_srv_stop) {
        fd_set fds;
        FD_ZERO(&fds);
        FD_SET(srv, &fds);
        timeval tv{0, 200000};
        if (select(srv + 1, &fds, nullptr, nullptr, &tv) > 0) {
            int c = accept(srv, nullptr, nullptr);
            if (c < 0) continue;
            char req[512] = {0};
            (void)recv(c, req, sizeof req - 1, MSG_DONTWAIT);
            const char* ok = "ICY 200 OK\r\nServer: ssrz2rtcm\r\n\r\n";
            (void)send(c, ok, strlen(ok), MSG_NOSIGNAL);
            std::lock_guard<std::mutex> lk(g_cli_mtx);
            for (const auto& f : g_recent)
                (void)send(c, f.data(), f.size(), MSG_NOSIGNAL);
            g_clients.push_back(c);
        }
        else {
            /* Die SSR-Frames entstehen nur beim Eintreffen eines ZM002-Satzes
               (rund alle 20-30 s). Clients wie str2str/rtkrcv trennen aber
               nach wenigen Sekunden ohne Daten. Deshalb die zuletzt erzeugten
               Frames regelmaessig erneut senden. */
            static time_t last = 0;
            time_t now = time(nullptr);
            if (now - last >= 5 && !g_clients.empty()) {
                last = now;
                std::lock_guard<std::mutex> lk(g_cli_mtx);
                for (auto it = g_clients.begin(); it != g_clients.end(); ) {
                    bool dead = false;
                    for (const auto& f : g_recent) {
                        if (send(*it, f.data(), f.size(), MSG_NOSIGNAL) < 0) {
                            dead = true;
                            break;
                        }
                    }
                    if (dead) { close(*it); it = g_clients.erase(it); }
                    else ++it;
                }
            }
        }
    }
    close(srv);
}

static void ntrip_broadcast(const uint8_t* buf, size_t len)
{
    std::lock_guard<std::mutex> lk(g_cli_mtx);
    /* letzte Frames merken: neue Clients bekommen sie sofort, statt bis zum
       naechsten ZM002-Satz (bis zu 15 min) zu warten */
    g_recent.emplace_back(buf, buf + len);
    if (g_recent.size() > 16) g_recent.erase(g_recent.begin());
    for (auto it = g_clients.begin(); it != g_clients.end(); ) {
        ssize_t r = send(*it, buf, len, MSG_NOSIGNAL);
        if (r < 0) {
            close(*it);
            it = g_clients.erase(it);
        } else {
            ++it;
        }
    }
}

static void ntrip_start(int port)
{
    g_ntrip_port = port;
    g_srv_thread = std::thread(ntrip_server_thread);
    std::atexit([]() {                 /* Thread sauber beenden (sonst SEGV beim Exit) */
        g_srv_stop = true;
        if (g_srv_thread.joinable()) g_srv_thread.join();
    });
}

/* --- Broadcast-Ephemeriden aus dem Stream: IODE je Satellit merken ---------
   Der GEPOS-Datenstrom enthaelt neben den SSRZ-Bloecken auch RTCM-Ephemeriden
   (1019 GPS, 1020 GLO, 1042 BDS, 1046 GAL). RTKLIB akzeptiert SSR-Korrekturen
   nur, wenn ssr.iode zur jeweils gueltigen Broadcast-Ephemeride passt, daher
   wird die IODE hier mitgelesen und in die Orbit-Nachrichten eingetragen.
   Bitpositionen wie in RTKLIB decode_type1019/1020/1042/1046 (Bit 0 = MT). */
static int g_iode[7][64];
static bool g_iode_ready = false;

static inline uint32_t bitfield(const uint8_t* b, int pos, int len)
{
    uint32_t v = 0;
    for (int i = 0; i < len; i++) {
        int p = pos + i;
        v = (v << 1) | ((b[p >> 3] >> (7 - (p & 7))) & 1u);
    }
    return v;
}

static void track_rtcm_eph(const uint8_t* c, int len_bytes)
{
    if (!g_iode_ready) { std::memset(g_iode, 0xFF, sizeof g_iode); g_iode_ready = true; }
    if (len_bytes < 10) return;
    uint32_t mt = bitfield(c, 0, 12);
    int prn = (int)bitfield(c, 12, 6);
    int iode = -1, sys = 0;
    {
        static bool dbg[1300] = {false};
        if (mt < 1300 && !dbg[mt]) { dbg[mt] = true;
            fprintf(stderr, "EPHDBG mt=%u prn=%d len=%d\n", mt, prn, len_bytes); }
    }

    if      (mt == 1019) { sys = 1; iode = (int)bitfield(c, 48, 8); }
    else if (mt == 1020) { sys = 2; iode = (int)bitfield(c, 41, 7); }   /* tb */
    else if (mt == 1046) { sys = 3; iode = (int)bitfield(c, 30, 10); }
    else if (mt == 1042) { sys = 6;                                     /* aus toc */
                           double toc = bitfield(c, 49, 17) * 8.0;
                           iode = ((int)(toc / 720.0)) % 240; }
    else return;

    if (prn > 0 && prn < 64) {
        if (g_iode[sys][prn] != iode) {
            static const char sc[7] = {'?', 'G', 'R', 'E', 'J', 'S', 'C'};
            fprintf(stderr, "EPH %c%02d iode=%d\n", sc[sys], prn, iode);
        }
        g_iode[sys][prn] = iode;
    }
}

/* NTRIP-Server genau einmal starten; auch von main() aufrufbar, damit Port
   5003 schon vor dem ersten Frame offen ist (Clients koennen sich verbinden
   und warten auf Daten). */
static std::once_flag g_ntrip_once;
void ssrz_start_ntrip()
{
    std::call_once(g_ntrip_once, []() {
        ntrip_start(5003);
        /* Beim Abbruch (^C/SIGTERM) ueber exit() gehen, damit der atexit-Handler
           den Server-Thread joint. Ohne das raeumt die Static-Destruction
           waehrend der Thread noch laeuft -> Segmentation fault. */
        std::signal(SIGINT,  [](int) { std::exit(0); });
        std::signal(SIGTERM, [](int) { std::exit(0); });
    });
}

/* ---------------------------------------------------------------------------
 * RTCM3-Writer (Schritt 3) + SSR-Clock-Encoder (Schritt 4, MT 1058/1064/1241)
 * ------------------------------------------------------------------------- */
struct BitWriter {
    std::vector<uint8_t> data;
    size_t nbits = 0;
    void put(uint32_t v, int n) {
        for (int i = n - 1; i >= 0; i--) {
            if (nbits % 8 == 0) data.push_back(0);
            if ((v >> i) & 1) data.back() |= (uint8_t)(1u << (7 - (nbits % 8)));
            nbits++;
        }
    }
    void put_s(int32_t v, int n) {
        put((uint32_t)v & ((n < 32) ? ((1u << n) - 1u) : 0xFFFFFFFFu), n);
    }
};

static uint32_t crc24q(const uint8_t* buf, size_t len)
{
    uint32_t crc = 0;
    for (size_t i = 0; i < len; i++) {
        crc ^= (uint32_t)buf[i] << 16;
        for (int b = 0; b < 8; b++) {
            crc <<= 1;
            if (crc & 0x1000000u) crc ^= 0x1864CFBu;
        }
    }
    return crc & 0xFFFFFFu;
}

/* Kompletter RTCM3-Rahmen (D3 len payload CRC24Q), ohne I/O. */
static std::vector<uint8_t> build_rtcm_frame(const std::vector<uint8_t>& payload)
{
    size_t len = payload.size();
    std::vector<uint8_t> all;
    all.reserve(len + 6);
    all.push_back(0xD3);
    all.push_back((uint8_t)((len >> 8) & 0x03));
    all.push_back((uint8_t)(len & 0xFF));
    all.insert(all.end(), payload.begin(), payload.end());
    uint32_t crc = crc24q(all.data(), all.size());
    all.push_back((uint8_t)(crc >> 16));
    all.push_back((uint8_t)(crc >> 8));
    all.push_back((uint8_t)crc);
    return all;
}

static void write_rtcm_frame(const std::vector<uint8_t>& payload, FILE* f)
{
    std::vector<uint8_t> all = build_rtcm_frame(payload);
    std::fwrite(all.data(), 1, all.size(), f);
    ssrz_start_ntrip();
    ntrip_broadcast(all.data(), all.size());
}

#define SSRZ_MAXSAT 128
#define SSRZ_MAXSIG 32

typedef struct {
    int    sys = 0;                 // Table 10.1: 1..7
    int    prn = 0;
    double clk = 0.0;               // C0 [m]
    double clk_drift = 0.0;         // C1 [m/s]
    double orb[3] = {0, 0, 0};      // radial, along, cross [m]
    double cb[SSRZ_MAXSIG];         // code bias [m], index = signal bit
    double pb[SSRZ_MAXSIG];         // phase bias [m]
    int    pb_cont[SSRZ_MAXSIG];
    bool   has_cb[SSRZ_MAXSIG] = {false};
    bool   has_pb[SSRZ_MAXSIG] = {false};
} ssrz_sat_t;

typedef struct {
    bool valid = false;
    int  iod = 0;                   // ZDF005 / ZDF309
    int  t15 = 0;                   // ZDF050 (15-min)
    int  n_sat = 0;
    ssrz_sat_t sat[SSRZ_MAXSAT];
} ssrz_ssr_t;

static ssrz_ssr_t g_ssr;

/* ZM006: global VTEC spherical harmonic coefficients (TECU). */
struct ssrz_vtec_layer_t {
    double hgt_km = 0.0;                    // ionospheric layer height
    int    n_deg = 0;                       // spherical harmonic degree N
    int    m_ord = 0;                       // spherical harmonic order M
    std::vector<double> cos_coeff;          // order-major: m=0..M, n=m..N
    std::vector<double> sin_coeff;          // order-major: m=1..M, n=m..N
};
struct ssrz_vtec_t {
    bool   valid = false;
    int    t15 = 0;                         // ZDF050
    int    epoch = 0;                       // GPS TOW at reception
    int    udint = 0;                       // ZMB006 update interval [s]
    double res = 0.0;                       // TECU per integer step
    int    bin_p = 0;                       // 10 + ZDF331
    int    n_vtec = 0;                      // number of coefficients
    int    n_layers = 0;
    ssrz_vtec_layer_t layer[SSRZ_VTEC_MAXLAYERS];
};
static ssrz_vtec_t g_vtec;

/* Coefficient index in the ZM006/4076 order: for each order m, degrees
   n = m..N. cos: starts at m=0, sin: starts at m=1. */
static int vtec_cos_index(int n, int m, int n_deg)
{
    int idx = 0;
    for (int mm = 0; mm < m; mm++) idx += n_deg - mm + 1;
    return idx + (n - m);
}
static int vtec_sin_index(int n, int m, int n_deg)
{
    int idx = 0;
    for (int mm = 1; mm < m; mm++) idx += n_deg - mm + 1;
    return idx + (n - m);
}
static double vtec_cos(const ssrz_vtec_layer_t& l, int n, int m)
{
    if (n > l.n_deg || m > l.m_ord || n < m) return 0.0;
    int i = vtec_cos_index(n, m, l.n_deg);
    return (i >= 0 && i < (int)l.cos_coeff.size()) ? l.cos_coeff[i] : 0.0;
}
static double vtec_sin(const ssrz_vtec_layer_t& l, int n, int m)
{
    if (n > l.n_deg || m > l.m_ord || m < 1 || n < m) return 0.0;
    int i = vtec_sin_index(n, m, l.n_deg);
    return (i >= 0 && i < (int)l.sin_coeff.size()) ? l.sin_coeff[i] : 0.0;
}

static int ssr_tow() { return (g_gps_tow >= 0) ? g_gps_tow : (g_ssr.t15 * 900) % 604800; }

/* RTCM-Signalreihenfolge (RTKLIB ssr_sig_gps) - Basis fuer das SSRZ->RTCM-Mapping */
static const char* const rtcm_sig_gps[20] = {
    "1C","1P","1W","1S","1L","2C","2D","2S","2L","2X",
    "2P","2W","2Y","2M","5I","5Q","5X","1S","1L","1X"
};
static const char* const rtcm_sig_glo[13] = {
    "1C","1P","2C","2P","4A","4B","4X","6A","6B","6X","3I","3Q","3X"
};
static const char* const rtcm_sig_gal[19] = {
    "1A","1B","1C","1X","1Z","5I","5Q","5X","7I","7Q","7X","8I","8Q","8X","6A","6B","6C","6X","6Z"
};
static const char* const rtcm_sig_bds[19] = {
    "2I","2Q","2X","6I","6Q","6X","7I","7Q","7X","1D","1P","1X","5D","5P","5X","1A","","","6A"
};

static int rtcm_sig_index(int sys, const char* rinex)
{
    if (!rinex || !*rinex) return -1;
    const char* const* tab = nullptr;
    int n = 0;
    switch (sys) {
        case 1: tab = rtcm_sig_gps; n = 20; break;
        case 2: tab = rtcm_sig_glo; n = 13; break;
        case 3: tab = rtcm_sig_gal; n = 19; break;
        case 6: tab = rtcm_sig_bds; n = 19; break;
        default: return -1;
    }
    for (int i = 0; i < n; i++) {
        if (tab[i] && tab[i][0] && std::strcmp(tab[i], rinex) == 0) return i;
    }
    return -1;
}

/* SSR-Epoche schreiben: GLONASS nutzt einen 17-bit TOD in GLONASS-Zeit
   (UTC(SU)+3 h), alle anderen GNSS einen 20-bit TOW in GPS-Zeit. */
static void put_ssr_epoch(BitWriter& bw, int sys)
{
    int tow = ssr_tow();
    if (sys == 2) {
        int tod = ((tow + 10800 - 18) % 86400 + 86400) % 86400;   /* GPST -> GLO */
        bw.put((uint32_t)tod, 17);
    } else {
        bw.put((uint32_t)tow, 20);
    }
}
/* MT 1059 (GPS) / 1065 (GLO) / 1242 (GAL) / 1260 (BDS): SSR Code Bias */
static void gen_ssr_cbias(int sys, int mt, FILE* f)
{
    std::vector<int> idx;
    for (int k = 0; k < g_ssr.n_sat; k++) {
        if (g_ssr.sat[k].sys == sys) idx.push_back(k);
    }
    if (idx.empty()) return;
    int np = (sys == 2) ? 5 : 6;
    BitWriter bw;
    bw.put((uint32_t)mt, 12);
    put_ssr_epoch(bw, sys);   // TOW
    bw.put(11, 4);                                        // UDI
    bw.put(0, 1);                                         // multiple message
    bw.put((uint32_t)(g_ssr.iod & 0xF), 4);               // IOD SSR
    bw.put(0, 16);                                        // provider
    bw.put(0, 4);                                         // solution
    bw.put((uint32_t)idx.size(), 6);                      // number of satellites
    for (int k : idx) {
        const ssrz_sat_t& s = g_ssr.sat[k];
        struct Bias { int mode; int32_t val; };
        std::vector<Bias> biases;
        for (int b = 0; b < 32; b++) {
            if (!s.has_cb[b]) continue;
            int mi = rtcm_sig_index(sys, r3_signal_name(s.sys, b));
            if (mi < 0) continue;
            biases.push_back({mi, (int32_t)std::lround(s.cb[b] / 0.01)});
        }
        bw.put((uint32_t)(s.prn & ((1 << np) - 1)), np);
        bw.put((uint32_t)biases.size(), 5);                // nbias
        for (const Bias& bb : biases) {
            bw.put((uint32_t)bb.mode, 5);
            bw.put_s(bb.val, 14);                          // 0.01 m
        }
    }
    write_rtcm_frame(bw.data, f);
}
static void gen_ssr_orbit(int sys, int mt, FILE* f)
{
    std::vector<int> idx;
    for (int k = 0; k < g_ssr.n_sat; k++) {
        if (g_ssr.sat[k].sys == sys) idx.push_back(k);
    }
    if (idx.empty()) return;
    int np, ni, nj;
    switch (sys) {
        case 1: np = 6; ni = 8;  nj = 0; break;   // GPS
        case 2: np = 5; ni = 8;  nj = 0; break;   // GLONASS
        case 3: np = 6; ni = 10; nj = 0; break;   // Galileo
        case 6: np = 6; ni = 10; nj = 8; break;   // BDS
        default: np = 6; ni = 8; nj = 0; break;
    }
    BitWriter bw;
    bw.put((uint32_t)mt, 12);
    put_ssr_epoch(bw, sys);   // TOW
    bw.put(11, 4);                                        // UDI = 900 s
    bw.put(0, 1);                                         // multiple message
    bw.put(0, 1);                                         // satellite ref datum
    bw.put((uint32_t)(g_ssr.iod & 0xF), 4);               // IOD SSR
    bw.put(0, 16);                                        // provider
    bw.put(0, 4);                                         // solution
    bw.put((uint32_t)idx.size(), 6);                      // number of satellites
    for (int k : idx) {
        const ssrz_sat_t& s = g_ssr.sat[k];
        bw.put((uint32_t)(s.prn & ((1 << np) - 1)), np);
        int iode = 0, prn = s.prn;
        if (prn > 0 && prn < 64 && g_iode[sys][prn] >= 0) iode = g_iode[sys][prn];
        bw.put((uint32_t)(iode & ((1 << ni) - 1)), ni);           // IODE
        bw.put(0, nj);                                            // IODCRC
        bw.put_s((int32_t)std::lround(s.orb[0] / 1e-4), 22);      // radial  [1e-4 m]
        bw.put_s((int32_t)std::lround(s.orb[1] / 4e-4), 20);      // along   [4e-4 m]
        bw.put_s((int32_t)std::lround(s.orb[2] / 4e-4), 20);      // cross   [4e-4 m]
        bw.put_s(0, 21);                                          // dRadial [1e-6 m/s]
        bw.put_s(0, 19);                                          // dAlong  [4e-6 m/s]
        bw.put_s(0, 19);                                          // dCross  [4e-6 m/s]
    }
    write_rtcm_frame(bw.data, f);
}

/* MT 1058 (GPS) / 1064 (GLO) / 1241 (GAL) / 1259 (BDS): SSR Clock */
static void gen_ssr_clock(int sys, int mt, FILE* f)
{
    std::vector<int> idx;
    for (int k = 0; k < g_ssr.n_sat; k++) {
        if (g_ssr.sat[k].sys == sys) idx.push_back(k);
    }
    if (idx.empty()) return;
    int np = (sys == 1) ? 6 : (sys == 2 ? 5 : 6);
    BitWriter bw;
    bw.put((uint32_t)mt, 12);
    put_ssr_epoch(bw, sys);   // TOW
    bw.put(11, 4);                                        // UDI = 900 s
    bw.put(0, 1);                                         // multiple message
    bw.put((uint32_t)(g_ssr.iod & 0xF), 4);               // IOD SSR
    bw.put(0, 16);                                        // provider
    bw.put(0, 4);                                         // solution
    bw.put((uint32_t)idx.size(), 6);                      // number of satellites
    for (int k : idx) {
        const ssrz_sat_t& s = g_ssr.sat[k];
        bw.put((uint32_t)(s.prn & ((1 << np) - 1)), np);
        bw.put_s((int32_t)std::lround(s.clk / 1e-4), 22);         // C0 [1e-4 m]
        bw.put_s((int32_t)std::lround(s.clk_drift / 1e-6), 21);   // C1 [1e-6 m/s]
        bw.put_s(0, 27);                                          // C2
    }
    write_rtcm_frame(bw.data, f);
}

/* RTCM/IGS-SSR update interval index (IDF004) for a length in seconds. */
static int ssr_udi_index(int seconds)
{
    static const int tab[16] = {1, 2, 5, 10, 15, 30, 60, 120,
                                240, 300, 600, 900, 1800, 3600, 7200, 10800};
    if (seconds <= 0) return 0;
    int best = 0;
    for (int i = 0; i < 16; i++) {
        if (std::abs(tab[i] - seconds) < std::abs(tab[best] - seconds)) best = i;
    }
    return best;
}

/* VTEC-Korrektur als IGS-SSR-Nachricht 4076 / Subtype 201 (sphärische
   Harmonische). ZM006 überträgt Koeffizienten, kein VTEC-Gitter; 4076 ist
   daher die 1:1-Abbildung. (1265-1270 sind in RTKLIB Phase-Biases,
   1264 ist das VTEC-Gitter.) */
static bool put_ssr_vtec(BitWriter& bw)
{
    if (!g_vtec.valid || g_vtec.n_layers < 1) return false;
    int nlay = std::min(g_vtec.n_layers, SSRZ_VTEC_MAXLAYERS);

    bw.put(4076, 12);                                     // DF002
    bw.put(1, 3);                                         // IDF001 IGS SSR version
    bw.put(201, 8);                                       // IDF002 subtype (sph. harmonics)
    bw.put((uint32_t)((g_vtec.epoch > 0 ? g_vtec.epoch : ssr_tow()) % 604800), 20); // IDF003
    bw.put((uint32_t)ssr_udi_index(g_vtec.udint), 4);     // IDF004 update interval
    bw.put(0, 1);                                         // IDF005 multiple message
    bw.put((uint32_t)(g_ssr.iod & 0xF), 4);               // IDF007 IOD SSR
    bw.put(0, 16);                                        // IDF008 provider
    bw.put(0, 4);                                         // IDF009 solution
    bw.put(0, 9);                                         // IDF041 VTEC quality
    bw.put((uint32_t)(nlay - 1), 2);                      // IDF035 layers - 1

    for (int i = 0; i < nlay; i++) {
        const ssrz_vtec_layer_t& l = g_vtec.layer[i];
        int hgt = (int)std::lround(l.hgt_km / 10.0);      // IDF036 [10 km]
        if (hgt < 0) hgt = 0;
        if (hgt > 255) hgt = 255;
        int nd = l.n_deg;
        int mo = l.m_ord;
        if (nd < 1) nd = 1;                               // IDF037 min 1
        if (nd > 16) nd = 16;                             // IDF037 max 16
        if (mo < 1) mo = 1;                               // IDF038 min 1
        if (mo > nd) mo = nd;
        bw.put((uint32_t)hgt, 8);                         // IDF036 height
        bw.put((uint32_t)(nd - 1), 4);                    // IDF037 degree - 1
        bw.put((uint32_t)(mo - 1), 4);                    // IDF038 order - 1

        /* IDF039 cosine coefficients, order-major (m=0..M, n=m..N). */
        for (int m = 0; m <= mo; m++) {
            for (int n = m; n <= nd; n++) {
                double c = vtec_cos(l, n, m);
                if (!std::isfinite(c)) c = 0.0;           // NaN -> neutral
                long q = std::lround(c / 0.005);
                if (q < -32768) q = -32768;
                if (q > 32767) q = 32767;
                bw.put_s((int32_t)q, 16);
            }
        }
        /* IDF040 sine coefficients, order-major (m=1..M, n=m..N). */
        for (int m = 1; m <= mo; m++) {
            for (int n = m; n <= nd; n++) {
                double c = vtec_sin(l, n, m);
                if (!std::isfinite(c)) c = 0.0;           // NaN -> neutral
                long q = std::lround(c / 0.005);
                if (q < -32768) q = -32768;
                if (q > 32767) q = 32767;
                bw.put_s((int32_t)q, 16);
            }
        }
    }
    return true;
}

static void gen_ssr_vtec(FILE* f)
{
    BitWriter bw;
    if (!put_ssr_vtec(bw)) return;
    write_rtcm_frame(bw.data, f);
}


/* ZMB001 SSRZ High Rate Metadata Message Block (Table 9.7). Only the parts
   needed for ZDB003 are decoded; the remaining fields are skipped via the
   block length (ZDF021) in MetaMsg(). */
static void read_zmb001(std::vector<uint8_t>& bits, int tag)
{
    g_hr_meta = hr_meta_t{};
    int n_ghr = fields(bits, 11);                    // ZDF011
    if (tag == 1) n_ghr += 1;
    g_hr_meta.n_ghr = n_ghr;
    if (tag == 1) {
        int n_timing = fields(bits, 55) + 1;         // ZDF055
        for (int i = 0; i < n_timing; i++) {
            read_zdb018(bits);
            skip_bits(bits, (size_t)std::max(0, n_ghr)); // ZDF016 group mask
        }
    }
    int n_clk = fields(bits, 44);                    // ZDF044 (always 1)
    if (n_clk < 1) n_clk = 1;
    g_hr_meta.clk_res = fields(bits, 60) * 1e-4;     // ZDF060
    g_hr_meta.n_clk_rb = fields(bits, 42);           // ZDF042
    for (int i = 0; i < g_hr_meta.n_clk_rb; i++) {
        g_hr_meta.rb_clk.push_back(read_zdb021(bits, n_clk));
    }
    g_hr_meta.orb_p = fields(bits, 44);              // ZDF044 (0 or 1)
    if (g_hr_meta.orb_p == 1) {
        g_hr_meta.rad_res = fields(bits, 61) * 1e-4; // ZDF061
        g_hr_meta.n_orb_rb = fields(bits, 42);       // ZDF042
        for (int i = 0; i < g_hr_meta.n_orb_rb; i++) {
            g_hr_meta.rb_orb.push_back(read_zdb021(bits, 1));
        }
    }
    g_hr_meta.valid = true;
    fprintf(stderr, "ZMB001 tag=%d n_ghr=%d clk_res=%.4f m n_clk_rb=%d orb_p=%d rad_res=%.4f m n_orb_rb=%d\n",
            tag, g_hr_meta.n_ghr, g_hr_meta.clk_res, g_hr_meta.n_clk_rb,
            g_hr_meta.orb_p, g_hr_meta.rad_res, g_hr_meta.n_orb_rb);
}

/* ---------------------------------------------------------------------------
 * ZMB002 (Low Rate metadata): clock / orbit / velocity / code bias / phase bias
 * ------------------------------------------------------------------------- */
struct sig_mask_t {
    int gnss_mask = 0;                  // ZDF012
    std::vector<uint32_t> sig_masks;    // ZDF019 per GNSS (bit 31 = signal 1)
};
struct signal_rb_def_t {
    int gnss_mask = 0;                  // ZDF012
    std::vector<uint32_t> sig_masks;    // ZDF019 per GNSS
    int bin_size = 0;                   // ZDF046
};
struct lr_meta_t {
    bool valid = false;
    int  n_ghr = 0;
    int  n_lr_clk = 0;
    std::vector<int> clk_res_raw;               // ZDF062/063
    std::vector<rice_block_def_t> rb_clk;
    int  orb_p = 0;                             // ZDF044 (3 = radial/along/cross)
    std::vector<int> orb_res_raw;               // ZDF064/065/066
    std::vector<rice_block_def_t> rb_orb;
    int  n_vel = 0;
    std::vector<int> vel_res_raw;               // ZDF067/068/069
    std::vector<rice_block_def_t> rb_vel;
    int  cb_res_raw = 0;                        // ZDF070
    int  n_rb_cb = 0;
    std::vector<signal_rb_def_t> rb_cb;
    sig_mask_t cb_ref;                          // code bias reference signals
    sig_mask_t pb_sig;                          // phase bias signals
    int  pb_cr = 0, pb_bl = 0, pb_ofl = 0;      // ZDF071/072/073
    int  iono_flag = 0;                         // ZDF134
    int  iono_rsi = 0;                          // ZDB060 int_mp[0] (N coefficients)
    double iono_hgt = 0.0;                      // ZDB060 flt_mp[0] (layer height km)
    int  iono_nb_model = 0;                     // compute_order_list(rsi)
    std::vector<std::vector<int>> iono_orders;  // ZDB024 order bit masks
    std::vector<int> iono_bins;                 // ZDB024 p0
    std::vector<int> iod_len;                   // ZDB030 / ZDF199 (per GNSS 0..6)
};
static lr_meta_t g_lr_meta;

static int popcount7(int mask)                  // bits 15..9 = G,R,E,J,S,C,I
{
    int n = 0;
    for (int i = 0; i < 7; i++) if ((mask >> (15 - i)) & 1) n++;
    return n;
}

/* ZDB030 SSRZ BE IOD Definition Block (Table 7.27). Tag 1: ZDF012 GNSS mask,
   ZDF199 (4 bit) per GNSS, ZDF200 (PC(2,0)); tag 2: seven 4-bit IOD tags. */
static void read_zdb030(std::vector<uint8_t>& bits, int tag)
{
    if (tag == 2) {
        for (int i = 0; i < 7; i++) fields(bits, -1, 4, -1);  // ZDF201..ZDF207
    } else {
        int mask = fields(bits, 12);                          // ZDF012
        int n = popcount7(mask);
        g_lr_meta.iod_len.assign(7, 0);
        for (int i = 0; i < 7; i++) {
            if ((mask >> (15 - i)) & 1) {
                g_lr_meta.iod_len[i] = fields(bits, -1, 4, -1); // ZDF199
            }
        }
        fields(bits, -1, 2, 0);                               // ZDF200 PC(2,0)
    }
}

/* ZDB020 SSRZ Signal Bit Mask Block (Table 7.18): ZDF012 + ZDF019 per GNSS. */
static sig_mask_t read_zdb020(std::vector<uint8_t>& bits)
{
    sig_mask_t sm;
    sm.gnss_mask = fields(bits, 12);                              // ZDF012
    for (int i = 0; i < 7; i++) {
        if ((sm.gnss_mask >> (15 - i)) & 1) {
            uint32_t m = 0;
            for (int b = 0; b < 32; b++) {
                m = (m << 1) | (uint32_t)fields(bits, -1, 1, -1);  // ZDF019 (32 bit)
            }
            sm.sig_masks.push_back(m);
        }
    }
    return sm;
}

/* ZMB002 SSRZ Low Rate Metadata Message Block (Table 9.8). */
static void read_zmb002(std::vector<uint8_t>& bits, int tag)
{
    g_lr_meta = lr_meta_t{};
    int n_g = fields(bits, 10);                               // ZDF010
    if (tag == 2) n_g += 1;
    g_lr_meta.n_ghr = n_g;
    int n_g_mask = std::max(1, NavSysLow.numGroups);           // NG(LR) from ZMB011
    int n_timing = fields(bits, 55) + 1;                      // ZDF055 -> NTiming
    for (int i = 0; i < n_timing; i++) {
        read_zdb018(bits);                                    // ZDB018
        skip_bits(bits, (size_t)n_g_mask);                    // ZDF016 group mask
    }
    read_zdb030(bits, tag);                                   // ZDB030
    g_lr_meta.n_lr_clk = fields(bits, 44);                    // ZDF044 clock params
    g_lr_meta.clk_res_raw.push_back(fields(bits, 62));        // ZDF062
    if (g_lr_meta.n_lr_clk == 2) {
        g_lr_meta.clk_res_raw.push_back(fields(bits, 63));    // ZDF063
    }
    int n_rb = fields(bits, 42);                              // ZDF042 clock blocks
    for (int i = 0; i < n_rb; i++) {
        g_lr_meta.rb_clk.push_back(read_zdb021(bits, std::max(1, g_lr_meta.n_lr_clk)));
    }
    g_lr_meta.orb_p = fields(bits, 44);                       // ZDF044 orbit params
    if (g_lr_meta.orb_p == 3) {
        g_lr_meta.orb_res_raw.push_back(fields(bits, 64));    // ZDF064 radial
        g_lr_meta.orb_res_raw.push_back(fields(bits, 65));    // ZDF065 along
        g_lr_meta.orb_res_raw.push_back(fields(bits, 66));    // ZDF066 cross
    }
    n_rb = fields(bits, 42);                                  // ZDF042 orbit blocks
    for (int i = 0; i < n_rb; i++) {
        g_lr_meta.rb_orb.push_back(read_zdb021(bits, std::max(1, g_lr_meta.orb_p)));
    }
    g_lr_meta.n_vel = fields(bits, 44);                       // ZDF044 velocity params
    if (g_lr_meta.n_vel == 3) {
        g_lr_meta.vel_res_raw.push_back(fields(bits, 67));    // ZDF067 radial
        g_lr_meta.vel_res_raw.push_back(fields(bits, 68));    // ZDF068 along
        g_lr_meta.vel_res_raw.push_back(fields(bits, 69));    // ZDF069 cross
        n_rb = fields(bits, 42);                              // ZDF042 velocity blocks
        for (int i = 0; i < n_rb; i++) {
            g_lr_meta.rb_vel.push_back(read_zdb021(bits, 3));
        }
    }
    g_lr_meta.cb_res_raw = fields(bits, 70);                  // ZDF070
    fprintf(stderr, "  ZMB002 cb_res_raw=%d -> %.4f m\n", g_lr_meta.cb_res_raw,
            g_lr_meta.cb_res_raw * 1e-4);
    g_lr_meta.n_rb_cb = fields(bits, 45);                     // ZDF045
    for (int i = 0; i < g_lr_meta.n_rb_cb; i++) {
        signal_rb_def_t rb;
        sig_mask_t sm = read_zdb020(bits);                    // ZDB020
        rb.gnss_mask = sm.gnss_mask;
        rb.sig_masks = sm.sig_masks;
        rb.bin_size = fields(bits, 46);                       // ZDF046
        g_lr_meta.rb_cb.push_back(rb);
    }
    g_lr_meta.cb_ref = read_zdb020(bits);                     // code bias ref signals
    g_lr_meta.pb_sig = read_zdb020(bits);                     // phase bias signals
    g_lr_meta.pb_cr  = fields(bits, 71);                      // ZDF071
    g_lr_meta.pb_bl  = fields(bits, 72);                      // ZDF072
    g_lr_meta.pb_ofl = fields(bits, 73);                      // ZDF073
    g_lr_meta.iono_flag = fields(bits, 134);                  // ZDF134
    if (g_lr_meta.iono_flag == 1) {
        zdb060_t m = read_zdb060(bits);                       // ZDB060
        g_lr_meta.iono_rsi = m.int0;
        g_lr_meta.iono_hgt = (double)m.flt0;
        g_lr_meta.iono_nb_model = compute_order_list(m.int0);
        fields(bits, 74);                                     // ZDF074
        read_zdb023(bits, std::max(1, g_lr_meta.iono_nb_model),
                    g_lr_meta.iono_orders, g_lr_meta.iono_bins);
        fprintf(stderr, "  ZMB002 iono: rsi=%d hgt=%.1f km orders=%zu\n",
                g_lr_meta.iono_rsi, g_lr_meta.iono_hgt, g_lr_meta.iono_orders.size());
    }
    g_lr_meta.valid = true;
    fprintf(stderr, "ZMB002 tag=%d n_g=%d clk=%d c0=%d orb_p=%d n_orb=%zu vel=%d cb=%d pb(%d,%d,%d) iono=%d\n",
            tag, n_g, g_lr_meta.n_lr_clk,
            g_lr_meta.clk_res_raw.empty() ? 0 : g_lr_meta.clk_res_raw[0],
            g_lr_meta.orb_p, g_lr_meta.rb_orb.size(), g_lr_meta.n_vel,
            g_lr_meta.n_rb_cb, g_lr_meta.pb_cr, g_lr_meta.pb_bl,
            g_lr_meta.pb_ofl, g_lr_meta.iono_flag);
}

/* ZDB023 SSRZ Compressed Coefficient Data Block Definition (Table 7.21):
   ZDF042 + ZDB024 (order bit mask over nb_model bits + ZDF043 p0) per block. */
static void read_zdb023(std::vector<uint8_t>& bits, int nb_model,
                        std::vector<std::vector<int>>& orders,
                        std::vector<int>& bins)
{
    int n_rb = fields(bits, 42);                          // ZDF042
    for (int i = 0; i < n_rb; i++) {
        std::vector<int> mask;
        for (int b = 0; b < nb_model; b++) {
            mask.push_back(fields(bits, -1, 1, -1));      // ZDF116
        }
        orders.push_back(mask);
        bins.push_back(fields(bits, 43));                 // ZDF043
    }
}

/* ZMB004-2 SSRZ Gridded Troposphere Correction Metadata (Table 9.13) */
static void read_zmb004_2(std::vector<uint8_t>& bits)
{
    read_zdb018(bits);                         // ZDB018 GRT Timing Block
    read_zdb060(bits);                         // ZDB060 GRT Model Parameters
    read_zmb004_components(bits);
}

/* ZMB004-3 SSRZ Gridded Troposphere Correction Metadata (Table 9.14) */
static void read_zmb004_3(std::vector<uint8_t>& bits)
{
    read_zdb044(bits);                         // ZDB044 grid-related timing
    read_zdb060(bits);                         // ZDB060 GRT Model Parameters
    read_zmb004_components(bits);
}

/* ZMB006 SSRZ Global VTEC Ionosphere Correction Metadata (Table 9.17).
   Tag 2/3: ZDB018 + ZDB060 + ZDF129 + ZDF081/ZDF082.
   Tag 4:   ZDB040 + ZDF082 + ZDF130 + per layer ZDB061 + ZDB023. */
static void read_zmb006(std::vector<uint8_t>& bits, int tag)
{
    g_vtec_meta = vtec_meta_t{};
    g_vtec_meta.tag = tag;

    if (tag == 2 || tag == 3) {
        std::pair<int, int> t = read_zdb018(bits);
        g_vtec_meta.udint = t.first;                    // ZDF053 [s]
        zdb060_t m = read_zdb060(bits);                 // ZDB060
        g_vtec_meta.enc_type = fields(bits, 129);       // ZDF129
        int res_raw = (tag == 2) ? fields(bits, 81)     // ZDF081
                                 : fields(bits, 82);    // ZDF082
        g_vtec_meta.res = (tag == 2) ? res_raw * 1e-3 : res_raw * 1e-5;

        /* Table 15.4: int_mp = {N_vtec, n_layers, degree N, order M},
           flt_mp = {0.0, layer height [km]}. */
        if (m.int_mp.size() >= 4) {
            g_vtec_meta.n_vtec   = m.int_mp[0];
            g_vtec_meta.n_layers = m.int_mp[1];
            g_vtec_meta.layer[0].n_deg = m.int_mp[2];
            g_vtec_meta.layer[0].m_ord = m.int_mp[3];
        }
        if (m.flt_mp.size() >= 2) g_vtec_meta.layer[0].hgt_km = m.flt_mp[1];
        if (g_vtec_meta.n_layers < 1) g_vtec_meta.n_layers = 1;
        if (g_vtec_meta.n_layers > SSRZ_VTEC_MAXLAYERS)
            g_vtec_meta.n_layers = SSRZ_VTEC_MAXLAYERS;
    } else if (tag == 4) {
        int ui = fields(bits, 56) + 1;                  // ZDF056 (value + 1)
        fields(bits, 57);                               // ZDF057 offset
        g_vtec_meta.udint = ui;
        int res_raw = fields(bits, 82);                 // ZDF082
        g_vtec_meta.res = res_raw * 1e-5;
        int n = fields(bits, 130) + 1;                  // ZDF130 (value + 1)
        if (n > SSRZ_VTEC_MAXLAYERS) n = SSRZ_VTEC_MAXLAYERS;
        g_vtec_meta.n_layers = n;
        for (int i = 0; i < n; i++) {
            vtec_meta_layer_t& l = g_vtec_meta.layer[i];
            l.hgt_km = (double)fields(bits, 131);       // ZDB061: ZDF131
            l.n_deg  = fields(bits, 132);               // ZDF132
            l.m_ord  = fields(bits, 133);               // ZDF133
            std::vector<std::vector<int>> orders;
            std::vector<int> bins;
            read_zdb023(bits, std::max(1, l.m_ord + 1), orders, bins);
            g_vtec_meta.n_vtec += (l.n_deg + 1) * (l.n_deg + 2) / 2 -
                                  (l.n_deg - l.m_ord) * (l.n_deg - l.m_ord + 1) / 2;
        }
    } else {
        fprintf(stderr, "ZMB006: unsupported tag %d\n", tag);
        return;
    }

    g_vtec_meta.valid = g_vtec_meta.res > 0.0 && g_vtec_meta.n_layers > 0;
    fprintf(stderr, "ZMB006 tag=%d enc=%d res=%.6f TECU n_vtec=%d layers=%d ui=%d s\n",
            tag, g_vtec_meta.enc_type, g_vtec_meta.res, g_vtec_meta.n_vtec,
            g_vtec_meta.n_layers, g_vtec_meta.udint);
    for (int i = 0; i < g_vtec_meta.n_layers; i++) {
        fprintf(stderr, "  layer %d: h=%.1f km N=%d M=%d\n", i,
                g_vtec_meta.layer[i].hgt_km, g_vtec_meta.layer[i].n_deg,
                g_vtec_meta.layer[i].m_ord);
    }
}

/* ZMB012 SSRZ Metadata Message (Table 9.6): sequence of
   { ZDF020 tag, ZDF003 block type, ZDF021 block length [bit], block }. */
static void MetaMsg(std::vector<uint8_t>& bits)
{
    int zdf020 = fields(bits, 20);
    while (zdf020 != 0 && !bits.empty()) {
        int md_type = fields(bits, 3);         // ZDF003 metadata type number
        int n_bits  = fields(bits, 21);        // ZDF021 block length in bits
        size_t before = bits.size();
        if (md_type == 6) {
            read_zmb006(bits, zdf020);         // global VTEC harmonics
        } else if (md_type == 4 && zdf020 == 2) {
            read_zmb004_2(bits);
        } else if (md_type == 4 && zdf020 == 3) {
            read_zmb004_3(bits);
        } else if (md_type == 3 && zdf020 == 1) {
            read_zmb003_1(bits);
        } else if (md_type == 3 && zdf020 == 2) {
            read_zmb003_2(bits);
        } else if (md_type == 2) {
            /* ZMB002 (low rate metadata): rice block definitions for clock,
               orbit, velocity and code bias. */
            g_lr_tag = zdf020;
            read_zmb002(bits, zdf020);
        } else if (md_type == 1) {
            read_zmb001(bits, zdf020);
        } else {
            if (md_type == 4 || md_type == 3) {
                fprintf(stderr, "ZMB%03d: unsupported tag %d\n", md_type, zdf020);
            }
            skip_bits(bits, (size_t)std::max(0, n_bits));
        }
        size_t used = before - bits.size();
        if ((int)used != n_bits) {
            fprintf(stderr, "ZMB012: md_type=%d tag=%d used %zu of %d bits\n",
                    md_type, zdf020, used, n_bits);
            if (used < (size_t)n_bits) skip_bits(bits, (size_t)n_bits - used);
        }
        zdf020 = fields(bits, 20);
    }
}

void MetaSatGroup(std::vector<uint8_t>& bits, metadata_t& md) {
    // Implement the decoding logic for Satellite Group Definition
    auto md_tag = fields(bits, 20); // ZDF020 SSRZ Metadata Tag
    if (md_tag == 3) { // satellite group definition metadata block ZMB011-1 & ZMB011-3
        auto zdf005 = fields(bits, 5);                      // ZDF005 SSRZ Metadata IOD
    }
    if (md_tag == 1 || md_tag == 3) ZMB(11, bits, md_tag);  // ZMB011 Satellite Group Definition Metadata Block
    // md->sat_gr = nullptr; // Placeholder assignment
    // TBC:return ???
}

std::pair<double, double> DNU_compute_triangle(const std::pair<double, double>& r1, const std::pair<double, double>& r2, double ss, double ds, bool point_pos) {
    // Calculate the distance between r1 and r2
    double s12 = std::hypot(r2.first - r1.first, r2.second - r1.second);
    std::cerr << "compute_triangle: s12 (distance between r1 and r2) = " << s12 << std::endl;

    // Calculate the angle between r1 and r2
    double t12 = std::atan2(r2.second - r1.second, r2.first - r1.first);
    std::cerr << "compute_triangle: t12 (angle between r1 and r2) = " << t12 << std::endl;

    // Calculate the distances s13 and s23
    double s13 = s12 + ss - ds / 2.0;
    double s23 = s13 + ds;
    std::cerr << "compute_triangle: s13 = " << s13 << ", s23 = " << s23 << std::endl;

    // Check if the triangle inequality is satisfied
    if (s13 + s12 <= s23 || s13 + s23 <= s12 || s12 + s23 <= s13) {
        std::cerr << "compute_triangle: Triangle inequality violated. s12 = " << s12
                  << ", s13 = " << s13 << ", s23 = " << s23 << std::endl;
        return {std::nan(""), std::nan("")};
    }

    // Check if the law of cosines calculation is valid
    double cos_alpha_numerator = (s13 * s13 + s12 * s12 - s23 * s23);
    double cos_alpha_denominator = (2.0 * s13 * s12);
    if (cos_alpha_denominator == 0 || std::abs(cos_alpha_numerator / cos_alpha_denominator) > 1.0) {
        std::cerr << "compute_triangle: Invalid input for acos. Numerator = " << cos_alpha_numerator
                  << ", Denominator = " << cos_alpha_denominator << std::endl;
        return {std::nan(""), std::nan("")};
    }

    // Calculate the angle alpha using the law of cosines
    double alpha = std::acos(cos_alpha_numerator / cos_alpha_denominator);
    std::cerr << "compute_triangle: alpha (angle) = " << alpha << std::endl;

    // Determine the angle t3 based on point_pos
    double t3 = point_pos ? t12 - alpha : t12 + alpha;
    std::cerr << "compute_triangle: t3 (angle for r3) = " << t3 << std::endl;

    // Calculate the coordinates of r3
    double r3_x = r1.first + s13 * std::cos(t3);
    double r3_y = r1.second + s13 * std::sin(t3);
    std::cerr << "compute_triangle: r3_x = " << r3_x << ", r3_y = " << r3_y << std::endl;

    return {r3_x, r3_y};
}

void DNU_add_baseline(const std::pair<double, double>& r1, const std::pair<double, double>& r2,
                    const std::pair<double, double>& r3, bool add_left, bool add_right, bool point_pos,
                    std::vector<std::pair<double, double>>& r1_list, std::vector<std::pair<double, double>>& r2_list) {
    if (add_left && !add_right) {
        if (point_pos) {
            // r3 is on the left of s12 --> s13 has to be used
            r1_list.push_back(r1);
            r2_list.push_back(r3);
        } else {
            // r3 is on the right of s12 --> s23 has to be used
            r1_list.push_back(r2);
            r2_list.push_back(r3);
        }
    } else if (!add_left && add_right) {
        if (point_pos) {
            // r3 is on the left of s12 --> s23 has to be used
            r1_list.push_back(r3);
            r2_list.push_back(r2);
        } else {
            // r3 is on the right of s12 --> s13 has to be used
            r1_list.push_back(r3);
            r2_list.push_back(r1);
        }
    } else if (add_left && add_right) {
        if (point_pos) {
            r1_list.push_back(r1);
            r2_list.push_back(r3);
            r1_list.push_back(r3);
            r2_list.push_back(r2);
        } else {
            r1_list.push_back(r2);
            r2_list.push_back(r3);
            r1_list.push_back(r3);
            r2_list.push_back(r1);
        }
    }
}
/* ZM013 */
void MetaGrid(std::vector<uint8_t>& bits, metadata_t& md) {
    // Implement the decoding logic for Metadata Grid Definition
    // ZM013 -> ZMB013 -> ZDB012 -> ZDB010 -> ZDB001 / ZDB011
    auto gd_tag = fields(bits, 20);   // ZDF020 SSRZ Grid Definition Tag <END OF ZM013->ZMB013
    fprintf(stderr, "ZM013 MetaGrid -> gd_tag=%d\n", gd_tag);
    int zdf101 = 0, zdf102 = -1, zdf092_bl_m = -1, zdf093_bl_n = -1, zdf096a = -1;
    double dx0 =-1, dx1 = -1;
    if (gd_tag == 3 || gd_tag == 4) {
        //ZMB(13, bits, gd_tag);      // ZMB013 Grid Definition Metadata Block (Page 87)
        auto zdf091 = fields(bits, 91);      // ZDF091 Number of Grids "Ngrid"
        fprintf(stderr, "ZM013 Ngrid = %d", zdf091);
        if (gd_tag == 4) {
            auto zdf092 = fields(bits, 92);  // ZDF092 Order Part "m" of gridpoint cordinate resolution
            auto zdf093 = fields(bits, 93);  // ZDF093 Intenger Part "n" of gridpoint cordinate resolution
            // 𝑑𝑥 = 𝑛 ⋅ 10^-(2+m)
            dx0 = zdf093 * pow(10, -(2 + zdf092)); // final resolution in km
            dx1 = zdf093 * pow(10, -1 * (zdf092 + 2));
            fprintf(stderr, "ZM013 dx=n*10^-(2+m) n(ZDF093)=%d m(ZDF092)=%d -> dx0=%frad dx1=%f\n", zdf093, zdf092, dx0*1000,dx1*1000);
            zdf102 = fields(bits,102);  // ZDF102 Grid Point Height resolution
            fprintf(stderr, " ZDF092=%d, ZDF093=%d, ZDF102=%d\n", zdf092, zdf093, zdf102);
        } else { fprintf(stderr, "\n"); } // <END OF ZMB013->ZDB012
        for (int i = 0; i < zdf091; ++i) {   // ZDB012 SSRZ Grid Definition Block (Page 52ff)
            // auto gridInfo = ZDB(12, bits); // Repeat ZDB(12) for the number of grids specified by ZDF091
            if ( gd_tag == 3 || gd_tag == 4 ) {
                auto zdf105  = fields(bits, 105); // ZDF105 Grid ID
                auto zdf106  = fields(bits, 106); // ZDF106 Grid IOD
                if ( gd_tag == 3) {                     // zdf092a + zdf093a => only valid for the grid defined in this block.
                    zdf092_bl_m = fields(bits, 92);     // ZDF092 Order Part "m" of gridpoint cordinate resolution
                    zdf093_bl_n = fields(bits, 93);     // ZDF093 Intenger Part "n" of gridpoint cordinate resolution
                    dx0         = zdf093_bl_n * pow(10, -(2 + zdf092_bl_m)); // ZDB012 zdf092(m)=5 zdf093(n)=28 dx0 = 0.002800rad 
                    dx1         = 14 * pow(10, -1 * (6 + 2));                // ZDB012 zdf092(m)=6 zdf093(n)=14 dx=1.4e-07 dx1 = 0.000140rad
                    // fprintf(stderr, "ZM013 dx=n*10^-(2+m) n(ZDF093)=%d m(ZDF092)=%d -> dx0=%frad -> %.3f° dx1=%frad -> %.3f°\n", zdf093a, zdf092a, dx0*1000,dx0*180*1000,dx1*1000, dx1*180*1000);
                }
                auto zdf094  = fields(bits, 94);  // ZDF094 Number of Chains per Grid "Nchain"
                fprintf(stderr, "ZM013 Chain #%d Grid_ID=%02d IOD=%d m=%d n=%d Nchain=%d \n", i+1, zdf105, zdf106, zdf092_bl_m, zdf093_bl_n, zdf094);
                /* ZDB010 SSRZ Compressed Chain Block, includes all parameters to reconstruct the Npts/chain grid points per chain,
                          repeated for all chains per grid
                   The SSRZ Compressed Chain Block provides six parameters for the third and each subsequent point (ds,ds):
                   - Use Baseline Flag       (ZDF095 -> 097),
                   - Point Position Flag     (ZDF096 -> 098),
                   - Add Baseline Left Flag  (ZDF097 -> 099) and
                   - Add Baseline Right Flag (ZDF098 -> 100).
                   The Use Baseline Flag should be always 1 for the third point of a chain as only one baseline has been defined so far
                   and this current baseline has to be used. For other points it could also be zero, indicating that the next baseline from
                   a list has to be used. The Add Baseline Left Flag or Add Baseline Right Flag indicate if one or even two additional
                   baselines (defined by one of the current baseline points and the third triangle point) have to be added to a list.
                   The direction of the additional baseline vectors is described in the Flag Data Field Notes. If both flags are set first, the
                   baseline derived from the Add Baseline Left Flag is added to the list.
                   The previously mentioned flags describe the iterative path along a chain.
                   The third point of each reached triangle r3 is reconstructed together with corresponding Point Position Flag in the
                   following fashion ...
                */
                for (int j = 0; j < zdf094; ++j) {   // ZDB010 Compressed Chain Block (Table 7.12)
                    int n_pts = fields(bits, 95);    // ZDF095 Npts/chain (+1 offset in fields())
                    if (j == 0) g_grid_chains[zdf105].clear();
                    g_grid_chains[zdf105].push_back(n_pts);
                    int p0    = fields(bits, 96);    // ZDF096 bin size for first chain point
                    if (n_pts < 1) break;
                    int_fast64_t lat_i = ZDB001(bits, p0);
                    int_fast64_t lon_i = ZDB001(bits, p0);
                    double lat0 = dx0 * (double)lat_i;   // rad
                    double lon0 = dx0 * (double)lon_i;   // rad
                    std::array<double, 2> r1 = {lat0, lon0};
                    std::array<double, 2> r2 = r1;
                    std::vector<double> ss, ds, heights;
                    std::vector<int> bfl, pfl, lfl, rfl;
                    int p_dl = -1;

                    if (n_pts > 1) {
                        p_dl = fields(bits, 96);     // ZDF096 bin size for chain deltas
                        std::vector<int_fast64_t> d(2 * (n_pts - 1));
                        for (int k = 0; k < 2 * (n_pts - 1); k++) {
                            d[k] = ZDB001(bits, p_dl);
                        }
                        r2 = {lat0 + dx0 * (double)d[0], lon0 + dx0 * (double)d[1]};
                        for (int k = 2; k + 1 < 2 * (n_pts - 1); k += 2) {
                            ds.push_back(dx0 * (double)d[k]);
                            ss.push_back(dx0 * (double)d[k + 1]);
                        }
                        for (int k = 0; k < n_pts - 2; k++) bfl.push_back(fields(bits,  97));
                        for (int k = 0; k < n_pts - 2; k++) pfl.push_back(fields(bits,  98));
                        for (int k = 0; k < n_pts - 2; k++) lfl.push_back(fields(bits,  99));
                        for (int k = 0; k < n_pts - 2; k++) rfl.push_back(fields(bits, 100));
                    }

                    int zdf101 = 0, zdf102 = 0;
                    if (gd_tag == 3) {
                        zdf101 = fields(bits, 101);
                        if (zdf101 == 1) {
                            zdf102 = fields(bits, 102);
                            int p_h0 = fields(bits, 96);
                            int h0 = zdf102 * (int)ZDB001(bits, p_h0);
                            heights.push_back((double)h0);
                            int p_dh = fields(bits, 96);
                            for (int k = 1; k < n_pts; k++) {
                                h0 += zdf102 * (int)ZDB001(bits, p_dh);
                                heights.push_back((double)h0);
                            }
                        }
                    }

                    fprintf(stderr, "ZDB010 GridID=%d n_pts=%d p0=%d p_dl=%d lat0=%.7f deg lon0=%.7f deg\n",
                            zdf105, n_pts, p0, p_dl, lat0 * 180.0 / M_PI, lon0 * 180.0 / M_PI);
                    MakeGrid grid(r1, r2, ss, ds, bfl, pfl, lfl, rfl, heights);
                    export_to_geojson_3d(grid, "ssrz_gridID_" + std::to_string(zdf105) + ".geojson");



                    /* ZDB011 SSRZ Predictor Point Indicator Block (only present if ZDF103==1).
                       Per point (Npts/chain-3 blocks) three ZDF104 indicators follow. */
                    auto zdf103 = fields(bits, 103);
                    if (zdf103 == 1) {
                        for (int k = 0; k < n_pts - 3; k++) {
                            (void)fields(bits, 104);   // delta a
                            (void)fields(bits, 104);   // delta b
                            (void)fields(bits, 104);   // delta c
                        }
                    }
                    //}

                    /* Chapter 3.7.3.3 SSRZ Compressed Chain Data Block
                    /  - The number of SSRZ Rice Blocks (per chain) is indicated by the attribute “predictor application flag”
                       - As the efficiency of the predictor application depends on the data itself, SSRZ allows the adaptive
                         application and the attribute of the SSRZ Compressed Chain Data Block is part of correction message.
                         Table 3.4 illustrates the combination of attribute, Rice-parameters and SSRZ Rice Blocks for two chains.
                       - The SSRZ metadata required for the SSRZ Compressed Chain Data Block are the Default Rice-Parameters as
                         well as the grid definition including the number of grid points per chain. A correction message includes
                         SSRZ Rice Blocks and the (adaptive) attribute predictor flag. The last three lines of the table show the two
                         possible cases of SSRZ Rice Block transmission:
                         - In the first case the predictor is NOT applied and all 𝑵𝒑𝒕𝒔/𝒄𝒉𝒂𝒊𝒏 values (per chain) are part of one SSRZ Rice Block.
                         - In the second case the predictor is applied. Thus, the first value and the 𝑵𝒑𝒕𝒔/𝒄𝒉𝒂𝒊𝒏 − 𝟏 values of the chain
                           are transmitted in separated SSRZ Rice Blocks.
                        ZDF103 Gridded Data Predictor Points Flag
                        ZDF104 Predictor Point Indicator
                        ZDF315 SSRZ predictor flag
                        ZDB011 SSRZ Predictor Point Indicator Block
                    */

                    // ZDB001 Rice-encoded integer value - Lat
			        // lat = rdZDB001(bitArray, bitidx, ZDF096);
			        // lon = rdZDB001(bitArray, bitidx, ZDF096);
			        // dbg("lat=%lld,lon=%lld ",lat,lon);
                }
            }
        }
    }
    // TBC:return ???
}

uint32_t calc_crc_msg(const std::vector<uint8_t>& data) { // Compute CRC-24Q
    uint32_t crc = 0x000000;
    for (size_t j = 0; j < data.size()-3; ++j) { // Exclude the last 3 bytes (CRC)
        crc ^= (data[j] << 16);
        for (int k = 0; k < 8; ++k) {
            if (crc & 0x800000) {
                crc = (crc << 1) ^ 0x1864CFB;
            } else {
                crc <<= 1;
            }
        }
    }
    return crc & 0xFFFFFF;
}

// Hand-over output of Reed-Solomon decoding from main.cpp
/**
 * @brief Processes incoming SSRZ messages from a buffer, validates their CRC, and decodes their content.
 *
 * This function listens for SSRZ messages, which are encapsulated in a binary format. It performs the following steps:
 * - Removes the first 8 bytes (TPEG Syncword) from the buffer.
 * - Searches for the preamble byte (0xD3) to identify the start of a message.
 * - Decodes the message header to extract the message length.
 * - Validates the message using CRC-24Q.
 * - Extracts and processes the message content if the CRC check passes.
 * - Writes the buffer content to a file ("ssrz.out") for further analysis.
 *
 * The function specifically handles RTCM messages of type 4090 and subtype 7, which are Geo++ SSRZ messages.
 * If the message type or subtype does not match, the message is skipped.
 *
 * @param buffer A vector of bytes containing the incoming SSRZ data.
 *
 * @note
 * - RTCM (Radio Technical Commission for Maritime Services) messages are standardized binary messages used for GNSS corrections.
 * - Message type 4090 is a Geo++ SSRZ message, and subtype 7 indicates a specific SSRZ message format.
 * - The CRC-24Q algorithm is used to ensure message integrity.
 *
 * @warning
 * - If the buffer is too short to contain a valid message, the function will exit early.
 * - Messages with invalid CRC are skipped.
 * - Only messages of type 4090 and subtype 7 are processed; others are ignored.
 *
 * @file ssrzrcv.cpp
 */
 void ssrz_listener(std::vector<uint8_t> buffer) {
    std::lock_guard<std::mutex> lock(data_mutex);  // Ensure thread-safety
    std::cout << "ssrz_listener::in[" << buffer.size() << "]" << std::endl;
    // Add your specific data handling logic here

    // Entfernen der ersten 8 Bytes aus dem Buffer (TPEG Syncword, resulting from bytesOut_handler() )
    if (buffer.size() > 8) {
        buffer.erase(buffer.begin(), buffer.begin() + 8);
    }

    // Define the preamble byte
    const uint8_t preamble = 0xD3;
    static std::map<std::string, std::pair<int, size_t>> ssrz_stats; // Map to store message type, count, and total bytes

    // Initialize variables for decoding
    size_t ii = 0;
    std::string ssrz_msg_type; // Declare ssrz_msg_type as a string
    int zdf050;
    while (ii < buffer.size()) {
        // Check for the preamble
        if (buffer[ii] == preamble) {
            // Ensure there are enough bytes for the frame header
            if (ii + 3 > buffer.size()) break;

            // Extract the frame header (3 bytes)
            uint8_t frame_header[3] = {buffer[ii], buffer[ii + 1], buffer[ii + 2]};

            // Decode the frame header (8 bits preamble, 6 bits reserved, 10 bits message length)
            uint16_t msg_len = ((frame_header[1] & 0x3F) << 8) | frame_header[2];

            // Debug: Log the message length
            /* std::cout << "Debug: Message length decoded: " << msg_len;
            std::cout << " vs. Buffer size: " << (buffer.size()-6-ii) << std::endl;*/

            // Ensure the full message is available
            if (ii + 6 + msg_len > buffer.size()) break;

            // Extract the complete message for CRC validation
            std::vector<uint8_t> msg_complete(buffer.begin() + ii, buffer.begin() + ii + 6 + msg_len);
            uint32_t crc = calc_crc_msg(msg_complete);

            // Check if the CRC is valid
            uint32_t received_crc = (msg_complete.end()[-3] << 16) | (msg_complete.end()[-2] << 8) | msg_complete.end()[-1];
            if (crc == received_crc) {
                // Extract the message content
                std::vector<uint8_t> msg_content(buffer.begin() + ii + 3, buffer.begin() + ii + 3 + msg_len);
                // read_msg = ssrz_decoder.SSRZDecoder(msg_content, msg_len, dec_md, dec_corr, rec_lrm, do_not_use_msg)

                // Process the decoded message content
                if (msg_content.size() < 1) {
                    std::cerr << "Error: Message content is too short to decode." << std::endl;
                    ii += 6 + msg_len;
                    continue;
                }

                // Extract the message type (12 bits) and subtype (4 bits) from the message content
                if (msg_content.size() < 2) {
                    std::cerr << "Error: Message content is too short to decode type and subtype." << std::endl;
                    ii += 6 + msg_len;
                    continue;
                }

                uint16_t msg_type = (msg_content[0] << 4) | (msg_content[1] >> 4);
                track_rtcm_eph(msg_content.data(), (int)msg_content.size());
                if (msg_type != 4090) {
                    static bool warned[1300] = {false};
                    if (msg_type < 1300 && !warned[msg_type]) {
                        warned[msg_type] = true;
                        std::cerr << "RTCM message type " << msg_type
                                  << " empfangen (nicht ausgewertet)" << std::endl;
                    }
                    ii += 6 + msg_len;   // skip this frame, otherwise endless loop
                    continue;
                }

                uint8_t msg_subtype = msg_content[1] & 0x0F;
                if (msg_subtype != 7) {
                    std::cerr << "Error: Geo++ (4090) subtype " << static_cast<int>(msg_subtype) << " not supported." << std::endl;
                    ii += 6 + msg_len;   // skip this frame, otherwise endless loop
                    continue;
                }

                // Decode SSRZ Message Type Number Indicator (zdf002)
                std::vector<uint8_t> msg_content_bits;
                //std::cerr << "DBG: Hexdump: ";
                for (size_t i = 2; i < msg_content.size(); ++i) { // i = 2 -> Skip FF A7 Header
                    //std::cerr << std::hex << std::uppercase << static_cast<int>(msg_content[i]);
                    if (i < 2) continue;
                    for (int j = 7; j >= 0; --j) {
                        msg_content_bits.push_back((msg_content[i] >> j) & 0x01);
                        //fprintf(stderr, "%d", (msg_content[i] >> j) & 0x01);
                    }
                }
                //std::cerr << std::endl;

                //auto [zdf002, unpacked_bits] = fields(msg_content_bits, 2);
                int zdf002 = fields(msg_content_bits, 2);
                ssrz_msg_type = "ZM" + std::to_string(1000 + zdf002 + 1).substr(1);

                // Print the message type and subtype
                std::cout << "RTCM " << msg_type << "." << static_cast<int>(msg_subtype) << "." << (zdf002+1) << " " << ssrz_msg_type << "[" << msg_len << "]\n";

                // Ensure metadata is defined or included in the function scope
                // Metadata metadata; // Replace with the correct initialization or include the appropriate header file
                // Ensure corrections is defined or included in the function scope
                // Corrections corrections; // Replace with the correct initialization or include the appropriate header file
                // auto* dec_msg = nullptr; // Declare dec_msg as a pointer to the appropriate type

                /* SSRZ Statistics (sorted by occurrence):
                    Type: ZM013, Count: 305, Bytes: 20400
                    Type: ZM004, Count: 269, Bytes: 9042
                    Type: ZM003, Count: 200, Bytes: 62349
                    Type: ZM001, Count: 157, Bytes: 6222
                    DONE: ZM009, Count: 157, Bytes: 1256
                    DONE: ZM011, Count: 32, Bytes: 576
                    Type: ZM006, Count: 23, Bytes: 644
                    Type: ZM007, Count: 23, Bytes: 299
                    Type: Unknown, Count: 21, Bytes: 126
                    Type: ZM002, Count: 21, Bytes: 11836
                    Type: ZM005, Count: 21, Bytes: 3170  */

                /* if ((zdf002 == 0)
                    && (Metadata.md_gr != nullptr)
                    && (!Corrections.lr.empty())
                    && haveReceivedLowRateMessage) {
                    // SSRZ High Rate Correction Message (ZM001)
                } */

                if ((zdf002 == 0)) { // ZM001 && (metadata.md_gr != nullptr) && (corrections.lr != nullptr) && haveReceivedLowRateMessage) {
                    // SSRZ High Rate Correction Message (ZM001)
                    // ZMH001-1
                    zdf050 = fields(msg_content_bits, 50);  // SSRZ 15 minutes time tag
                    /* ZMH001-1: ZDF016 with NG(HR) bits. The satellite list of
                       the high rate corrections is the one of the still valid
                       low rate message (ZM002); the ZMD001-1 data blocks
                       (ZDB003) require the ZMB001 Rice block definitions. */
                    int n_ghr = std::max(1, NavSysHigh.numGroups);
                    int grp_hr = 0;
                    for (int i = 0; i < n_ghr; i++) {
                        grp_hr = (grp_hr << 1) | fields(msg_content_bits, 16, 1, -1);
                    }
                    fprintf(stderr, "ZM001 grp=%d ng_hr=%d n_sat=%ld rem=%zu\n",
                            grp_hr, n_ghr, (long)g_lr_sv_ids.size(), msg_content_bits.size());
                    /* ZMD001-1: ZDB003 (Compressed Satellite Parameter Block) per
                       rice block. Each block covers the GNSS selected by its
                       ZDF012 mask; p = ZDF302 + ZDF043, dx = res * 2^ZDF301. */
                    if (g_hr_meta.valid && !g_lr_sv_ids.empty()) {
                        long n_vals = 0, n_nan = 0;
                        double mn = 0, mx = 0;
                        for (size_t ri = 0; ri < g_hr_meta.rb_clk.size(); ri++) {
                            const rice_block_def_t& rb = g_hr_meta.rb_clk[ri];
                            int p0 = rb.bins.empty() ? 0 : rb.bins[0];
                            std::vector<size_t> idx;
                            for (size_t k = 0; k < g_lr_sv_ids.size(); k++) {
                                int gnss = g_lr_sv_ids[k] / 1000;   // 1..7 (Table 10.1)
                                if (((rb.gnss_mask >> (16 - gnss)) & 1)) idx.push_back(k);
                            }
                            if (idx.empty()) continue;
                            int a = fields(msg_content_bits, 301);
                            int b = fields(msg_content_bits, 302);
                            int p = b + p0;
                            double dx = g_hr_meta.clk_res * std::pow(2.0, a);
                            for (size_t k : idx) {
                                int_fast64_t raw = ZDB001(msg_content_bits, p);
                                if (raw == std::numeric_limits<int_fast64_t>::min()) {
                                    n_nan++;
                                } else {
                                    double v = dx * (double)raw;
                                    if (n_vals == 0) { mn = mx = v; }
                                    mn = std::min(mn, v);
                                    mx = std::max(mx, v);
                                }
                                n_vals++;
                            }
                        }
                        fprintf(stderr, "ZM001 clock values=%ld nan=%ld min=%.4f max=%.4f m rem=%zu\n",
                                n_vals, n_nan, mn, mx, msg_content_bits.size());
                    }
                                        // dec_msg = CorrHr(msg_content, metadata, corrections);
                    /* if (dec_msg && dec_msg->no_lr == 0) {
                        // corrections.update_hr(dec_msg);
                    } else {
                        dec_msg = nullptr;
                    }*/
                } else if ((zdf002 == 1)) { // ZM002 && (metadata.md_gr != nullptr)) {
                    // SSRZ Low Rate Correction Message (ZM002)
                    /* ZM002 header: ZDF050 comes before ZDF005/ZDF006 when the
                       corresponding ZMB002 uses tag 2, and after them for tag 1
                       (Table 8.3). */
                    if (g_lr_tag == 2) {
                        zdf050 = fields(msg_content_bits, 50);
                    }
                    int lr_iod = fields(msg_content_bits, 5);  // ZDF005 (u2)
                    int lr_ann = fields(msg_content_bits, 6);  // ZDF006 announcement bit
                    if (g_lr_tag != 2) {
                        zdf050 = fields(msg_content_bits, 50);
                    }
                    int n_g = std::max(1, NavSysLow.numGroups);
                    int grp = 0;
                    for (int i = 0; i < n_g; i++) {
                        grp = (grp << 1) | fields(msg_content_bits, 16, 1, -1); // ZDF016
                    }
                    int grp_idx = 0;
                    for (int i = 0; i < n_g; i++) {
                        if ((grp >> (n_g - 1 - i)) & 1) { grp_idx = i; break; }
                    }
                    const NavSysInfo_t& ginfo =
                        (!g_lr_groups.empty() && grp_idx < (int)g_lr_groups.size())
                            ? g_lr_groups[grp_idx] : NavSysLow;
                    /* ZDF018: per GNSS a satellite bit mask of maxSatID bits
                       (bit 0 = PRN 1), only for the GNSS of the selected group. */
                    g_lr_sv_ids.clear();
                    for (size_t gi = 0; gi < ginfo.count; gi++) {
                        int gid = ginfo.elements[gi].NavSysId;
                        int max_id = ginfo.elements[gi].maxSatID;
                        for (int k = 0; k < max_id; k++) {
                            int b = fields(msg_content_bits, 17, 1, -1);
                            if (b) g_lr_sv_ids.push_back(gid * 1000 + (k + 1));
                        }
                    }
                    /* ZDF309: SSRZ BE IOD sequence, one field per transmitted
                       satellite with length ZDF199 of its GNSS (from ZDB030). */
                    for (size_t k = 0; k < g_lr_sv_ids.size(); k++) {
                        int gi = g_lr_sv_ids[k] / 1000 - 1;             // 0..6
                        int len = (gi >= 0 && gi < (int)g_lr_meta.iod_len.size())
                                      ? g_lr_meta.iod_len[gi] : 0;
                        skip_bits(msg_content_bits, (size_t)std::max(0, len));
                    }
                    g_lr_sv_count = (long)g_lr_sv_ids.size();
                    /* ZDB003: low rate clock (C0/C1) and orbit corrections.
                       One block per ZDB021 rice block definition and parameter. */
                    if (g_lr_meta.valid && !g_lr_sv_ids.empty()) {
                        long n_c = 0, n_o = 0, n_nan = 0;
                        double cmn = 0, cmx = 0, omn = 0, omx = 0;
                        std::vector<double> cvals;
                        /* Zwischenmodell initialisieren (Satellitenliste). */
                        g_ssr = ssrz_ssr_t{};
                        g_ssr.valid = true;
                        g_ssr.iod = lr_iod;
                        g_ssr.t15 = zdf050;
                        g_ssr.n_sat = (int)std::min<size_t>(g_lr_sv_ids.size(), SSRZ_MAXSAT);
                        for (int k = 0; k < g_ssr.n_sat; k++) {
                            g_ssr.sat[k].sys = g_lr_sv_ids[k] / 1000;
                            g_ssr.sat[k].prn = g_lr_sv_ids[k] % 1000;
                        }
                        for (int ci = 0; ci < g_lr_meta.n_lr_clk &&
                                         ci < (int)g_lr_meta.clk_res_raw.size(); ci++) {
                            double res0 = g_lr_meta.clk_res_raw[ci] * 1e-4;
                            for (const rice_block_def_t& rb : g_lr_meta.rb_clk) {
                                int p0 = (ci < (int)rb.bins.size()) ? rb.bins[ci] : 0;
                                std::vector<size_t> idx;
                                for (size_t k = 0; k < g_lr_sv_ids.size(); k++) {
                                    int gnss = g_lr_sv_ids[k] / 1000;
                                    if (((rb.gnss_mask >> (16 - gnss)) & 1)) idx.push_back(k);
                                }
                                if (idx.empty()) continue;
                                int a = fields(msg_content_bits, 301);
                                int b = fields(msg_content_bits, 302);
                                int p = b + p0;
                                double dx = res0 * std::pow(2.0, a);
                                for (size_t k : idx) {
                                    int_fast64_t raw = ZDB001(msg_content_bits, p);
                                    if (raw == std::numeric_limits<int_fast64_t>::min()) {
                                        n_nan++;
                                    } else {
                                        double v = dx * (double)raw;
                                        if (n_c == 0) { cmn = cmx = v; }
                                        cmn = std::min(cmn, v);
                                        cmx = std::max(cmx, v);
                                        cvals.push_back(v);
                                        if (ci == 0 && k < (size_t)g_ssr.n_sat) g_ssr.sat[k].clk = v;
                                    }
                                    n_c++;
                                }
                            }
                        }
                        for (int oi = 0; oi < g_lr_meta.orb_p &&
                                         oi < (int)g_lr_meta.orb_res_raw.size(); oi++) {
                            double res0 = g_lr_meta.orb_res_raw[oi] * 1e-4;
                            for (const rice_block_def_t& rb : g_lr_meta.rb_orb) {
                                int p0 = (oi < (int)rb.bins.size()) ? rb.bins[oi] : 0;
                                std::vector<size_t> idx;
                                for (size_t k = 0; k < g_lr_sv_ids.size(); k++) {
                                    int gnss = g_lr_sv_ids[k] / 1000;
                                    if (((rb.gnss_mask >> (16 - gnss)) & 1)) idx.push_back(k);
                                }
                                if (idx.empty()) continue;
                                int a = fields(msg_content_bits, 301);
                                int b = fields(msg_content_bits, 302);
                                int p = b + p0;
                                double dx = res0 * std::pow(2.0, a);
                                for (size_t k : idx) {
                                    int_fast64_t raw = ZDB001(msg_content_bits, p);
                                    if (raw == std::numeric_limits<int_fast64_t>::min()) {
                                        n_nan++;
                                    } else {
                                        double v = dx * (double)raw;
                                        if (n_o == 0) { omn = omx = v; }
                                        omn = std::min(omn, v);
                                        omx = std::max(omx, v);
                                        if (oi < 3 && k < (size_t)g_ssr.n_sat) g_ssr.sat[k].orb[oi] = v;
                                    }
                                    n_o++;
                                }
                            }
                        }
                        /* ZDB003: low rate velocity (radial/along/cross),
                           resolution ZDF067-069 = 0.001 mm/s. */
                        long n_v = 0;
                        for (int vi = 0; vi < g_lr_meta.n_vel &&
                                         vi < (int)g_lr_meta.vel_res_raw.size(); vi++) {
                            double res0 = g_lr_meta.vel_res_raw[vi] * 1e-6;
                            for (const rice_block_def_t& rb : g_lr_meta.rb_vel) {
                                int p0 = (vi < (int)rb.bins.size()) ? rb.bins[vi] : 0;
                                std::vector<size_t> idx;
                                for (size_t k = 0; k < g_lr_sv_ids.size(); k++) {
                                    int gnss = g_lr_sv_ids[k] / 1000;
                                    if (((rb.gnss_mask >> (16 - gnss)) & 1)) idx.push_back(k);
                                }
                                if (idx.empty()) continue;
                                int a = fields(msg_content_bits, 301);
                                int b = fields(msg_content_bits, 302);
                                int p = b + p0;
                                for (size_t k : idx) {
                                    int_fast64_t raw = ZDB001(msg_content_bits, p);
                                    if (raw != std::numeric_limits<int_fast64_t>::min()) {
                                        double v = res0 * std::pow(2.0, a) * (double)raw;
                                        (void)v;
                                    }
                                    n_v++;
                                }
                            }
                        }
                        /* ZDB004: code bias per GNSS / signal / satellite.
                           n_para = sum over GNSS of satellites x effective
                           signals (signal mask minus reference signal). */
                        double cb_res0 = g_lr_meta.cb_res_raw * 1e-4;
                        long n_cb = 0;
                        for (const signal_rb_def_t& rb : g_lr_meta.rb_cb) {
                            int p0 = rb.bin_size;
                            long n_para = 0;
                            for (int gi = 0; gi < 7; gi++) {
                                if (!((rb.gnss_mask >> (15 - gi)) & 1)) continue;
                                int pos = 0;
                                for (int j = 0; j < gi; j++) if ((rb.gnss_mask >> (15 - j)) & 1) pos++;
                                uint32_t sm = (pos < (int)rb.sig_masks.size()) ? rb.sig_masks[pos] : 0;
                                long nsat = 0;
                                for (int id : g_lr_sv_ids) if (id / 1000 == gi + 1) nsat++;
                                n_para += nsat * __builtin_popcount(sm);
                            }
                            if (n_para == 0) continue;
                            int a = fields(msg_content_bits, 301);
                            int b = fields(msg_content_bits, 302);
                            int p = b + p0;
                            double dx = cb_res0 * std::pow(2.0, a);
                            for (int gi = 0; gi < 7; gi++) {
                                if (!((rb.gnss_mask >> (15 - gi)) & 1)) continue;
                                int pos = 0;
                                for (int j = 0; j < gi; j++) if ((rb.gnss_mask >> (15 - j)) & 1) pos++;
                                uint32_t sm = (pos < (int)rb.sig_masks.size()) ? rb.sig_masks[pos] : 0;
                                std::vector<size_t> sidx;
                                for (size_t k = 0; k < g_lr_sv_ids.size(); k++)
                                    if (g_lr_sv_ids[k] / 1000 == gi + 1) sidx.push_back(k);
                                if (sidx.empty()) continue;
                                for (int bit = 0; bit < 32; bit++) {
                                    if (!((sm >> (31 - bit)) & 1)) continue;  // MSB-first
                                    for (size_t k : sidx) {
                                        int_fast64_t raw = ZDB001(msg_content_bits, p);
                                        if (raw != std::numeric_limits<int_fast64_t>::min()) {
                                            double v = dx * (double)raw;
                                            if (n_cb < 4) fprintf(stderr, "  cb[%ld] bit=%d p=%d raw=%lld dx=%.6f v=%.4f\n",
                                                                  n_cb, bit, p, (long long)raw, dx, v);
                                            if (k < (size_t)g_ssr.n_sat) {
                                                g_ssr.sat[k].cb[bit] = v;
                                                g_ssr.sat[k].has_cb[bit] = true;
                                            }
                                        }
                                        n_cb++;
                                    }
                                }
                            }
                        }
                        /* ZDB032: phase bias, per GNSS / satellite / signal.
                           Each ZDB031 = ZDF310 flag, optional ZDF311 (pb_bl
                           bits) and ZDF312 (PC(1,0)). */
                        double pb_res = (g_lr_meta.pb_bl >= 0 && g_lr_meta.pb_bl < 32)
                                            ? (double)g_lr_meta.pb_cr / std::pow(2.0, g_lr_meta.pb_bl) : 0.0;
                        long n_pb = 0;
                        for (int gi = 0; gi < 7; gi++) {
                            if (!((g_lr_meta.pb_sig.gnss_mask >> (15 - gi)) & 1)) continue;
                            int pos = 0;
                            for (int j = 0; j < gi; j++) if ((g_lr_meta.pb_sig.gnss_mask >> (15 - j)) & 1) pos++;
                            uint32_t sm = (pos < (int)g_lr_meta.pb_sig.sig_masks.size())
                                              ? g_lr_meta.pb_sig.sig_masks[pos] : 0;
                            std::vector<size_t> sidx;
                            for (size_t k = 0; k < g_lr_sv_ids.size(); k++)
                                if (g_lr_sv_ids[k] / 1000 == gi + 1) sidx.push_back(k);
                            if (sidx.empty()) continue;
                            for (int bit = 0; bit < 32; bit++) {
                                if (!((sm >> (31 - bit)) & 1)) continue;
                                for (size_t k : sidx) {
                                    int flag = fields(msg_content_bits, 310);
                                    if (flag == 1) {
                                        uint32_t val = 0;
                                        for (int b = 0; b < 16 && b < g_lr_meta.pb_bl; b++)
                                            val = (val << 1) | (uint32_t)fields(msg_content_bits, -1, 1, -1);
                                        int cont = fields(msg_content_bits, -1, 1, 0);   // ZDF312
                                        if (k < (size_t)g_ssr.n_sat) {
                                            g_ssr.sat[k].pb[bit] = (double)val * pb_res;
                                            g_ssr.sat[k].pb_cont[bit] = cont;
                                            g_ssr.sat[k].has_pb[bit] = true;
                                        }
                                    }
                                    n_pb++;
                                }
                            }
                        }
                        /* ZDB008: satellite-dependent global ionosphere
                           coefficients. n_coeff per rice block from the
                           ZDB024 order masks, limited by n_coeff_max (rsi). */
                        long n_gsi = 0;
                        if (g_lr_meta.iono_flag == 1 && !g_lr_meta.iono_orders.empty()) {
                            int n_coeff_max = g_lr_meta.iono_rsi;
                            int n_coeff_tot = 0;
                            for (size_t ri = 0; ri < g_lr_meta.iono_orders.size(); ri++) {
                                int p0 = (ri < g_lr_meta.iono_bins.size()) ? g_lr_meta.iono_bins[ri] : 0;
                                int n_coeff = 0;
                                for (size_t lm = 0; lm < g_lr_meta.iono_orders[ri].size(); lm++) {
                                    if (g_lr_meta.iono_orders[ri][lm] != 1) continue;
                                    int add = (int)lm + 1;
                                    if ((int)lm + 1 + n_coeff_tot > n_coeff_max)
                                        add = n_coeff_max - n_coeff_tot;
                                    n_coeff += add;
                                }
                                n_coeff_tot += n_coeff;
                                long n_para = (long)n_coeff * (long)g_lr_sv_ids.size();
                                if (n_para <= 0) continue;
                                int a = fields(msg_content_bits, 301);
                                int b = fields(msg_content_bits, 302);
                                int p = b + p0;
                                for (long k = 0; k < n_para; k++) {
                                    ZDB001(msg_content_bits, p);
                                }
                                n_gsi += n_para;
                            }
                        }
                        fprintf(stderr, "ZM002 clock=%ld orbit=%ld vel=%ld cb=%ld pb=%ld gsi=%ld nan=%ld rem=%zu\n",
                                n_c, n_o, n_v, n_cb, n_pb, n_gsi, n_nan, msg_content_bits.size());
                        /* CSV-Dump des Zwischenmodells (Schnittstelle zum Encoder). */
                        if (g_ssr.valid) {
                            static FILE* fssr = nullptr;
                            if (!fssr) {
                                fssr = std::fopen("/tmp/ssr_dump.csv", "w");
                                if (fssr) {
                                    std::fprintf(fssr, "t15,iod,sys,prn,clk,rad,atr,ctr,cb_signals,pb_signals\n");
                                }
                            }
                            if (fssr) {
                                static const char sysc[8] = "GREJSCI";
                                for (int k = 0; k < g_ssr.n_sat; k++) {
                                    const ssrz_sat_t& s = g_ssr.sat[k];
                                    std::string cbs, pbs;
                                    for (int b = 0; b < 32; b++) {
                                        if (s.has_cb[b]) {
                                            const char* nm = r3_signal_name(s.sys, b);
                                            if (nm && *nm) {
                                                char buf[48];
                                                std::snprintf(buf, sizeof buf, "%s=%.4f;", nm, s.cb[b]);
                                                cbs += buf;
                                            }
                                        }
                                    }
                                    for (int b = 0; b < 32; b++) {
                                        if (s.has_pb[b]) {
                                            const char* nm = r3_signal_name(s.sys, b);
                                            if (nm && *nm) {
                                                char buf[48];
                                                std::snprintf(buf, sizeof buf, "%s=%.5f;", nm, s.pb[b]);
                                                pbs += buf;
                                            }
                                        }
                                    }
                                    std::fprintf(fssr, "%d,%d,%c,%d,%.4f,%.5f,%.5f,%.5f,%s,%s\n",
                                                 g_ssr.t15, g_ssr.iod,
                                                 (s.sys >= 1 && s.sys <= 7) ? sysc[s.sys - 1] : '?',
                                                 s.prn, s.clk, s.orb[0], s.orb[1], s.orb[2],
                                                 cbs.c_str(), pbs.c_str());
                                }
                                std::fflush(fssr);
                            }
                        }
                        /* RTCM3-SSR Clock ausgeben (Schritt 4). */
                        {
                            static FILE* frtcm = nullptr;
                            if (!frtcm) frtcm = std::fopen("/tmp/ssr_rtcm.bin", "wb");
                            if (frtcm) {
                                gen_ssr_clock(1, 1058, frtcm);   // GPS
                                gen_ssr_orbit(1, 1057, frtcm);   // GPS Orbit
                                gen_ssr_clock(2, 1064, frtcm);   // GLONASS
                                gen_ssr_orbit(2, 1063, frtcm);   // GLONASS Orbit
                                gen_ssr_clock(3, 1241, frtcm);   // Galileo
                                gen_ssr_orbit(3, 1240, frtcm);   // Galileo Orbit
                                gen_ssr_clock(6, 1259, frtcm);   // BDS
                                gen_ssr_orbit(6, 1258, frtcm);   // BDS Orbit
                                gen_ssr_cbias(1, 1059, frtcm);   // GPS Code-Bias
                                gen_ssr_cbias(2, 1065, frtcm);   // GLO Code-Bias
                                gen_ssr_cbias(3, 1242, frtcm);   // GAL Code-Bias
                                gen_ssr_cbias(6, 1260, frtcm);   // BDS Code-Bias
                                gen_ssr_vtec(frtcm);             // 4076 VTEC (ZM006)
                                std::fflush(frtcm);
                            }
                        }
                    }

                    // dec_msg = CorrLr(msg_content, metadata);
                    // corrections.update_lr(dec_msg);
                    haveReceivedLowRateMessage = true;
                } else if ((zdf002 == 2)) { // ZM003 && (metadata.md_gr != nullptr) && !metadata.grid_gr.empty() && haveReceivedLowRateMessage) {
                    // SSRZ Gridded Ionosphere Correction Message (ZM003)
                    zdf050 = fields(msg_content_bits, 50);  // SSRZ 15 minutes time tag
                    auto zdf105 = fields(msg_content_bits, 105); // SSRZ Grid ID
                    auto zdf106 = fields(msg_content_bits, 106); // SSRZ Grid IOD
                    /* ZDF016: satellite group list bit mask (NG(LR) bits).
                       Then ZDB006 repeats for every transmitted satellite
                       (all chains per satellite), see Table 8.4. */
                    if (!g_iono_meta.valid ||
                        g_grid_chains.find(zdf105) == g_grid_chains.end()) {
                        fprintf(stderr, "ZM003: no iono metadata/chains for grid %d\n", zdf105);
                    } else {
                        int n_g = std::max(1, g_iono_meta.n_lr_groups);
                        int sel = 0;
                        for (int i = 0; i < n_g; i++) {
                            sel = (sel << 1) | fields(msg_content_bits, 16, 1, -1); // ZDF016, 1 bit per group
                        }
                        const std::vector<int>& chain_pts = g_grid_chains[zdf105];
                        /* The number and order of the transmitted satellites is
                           given by the satellite list of the still valid low
                           rate message (ZM002). Until ZM002 is decoded, the
                           value block cannot be delimited reliably, so it is
                           skipped (the raw structure is already verified). */
                        long n_sat = g_lr_sv_count;
                        if (n_sat <= 0) {
                            fprintf(stderr, "ZM003 grid=%d: waiting for ZM002 satellite list, skipping values\n", zdf105);
                        } else {
                        double res0 = g_iono_meta.res;
                        int p0 = g_iono_meta.p0;
                        long n_vals = 0, n_nan = 0;
                        double mn = 0, mx = 0;
                        bool ok = true;
                        for (long s = 0; s < n_sat && ok; s++) {
                            for (size_t ch = 0; ch < chain_pts.size(); ch++) {
                                int np = chain_pts[ch];
                                int zdf315 = fields(msg_content_bits, 315);
                                if (zdf315 != 0) {
                                    fprintf(stderr, "ZM003: ZDF315=1 (predictor) not supported\n");
                                    ok = false;
                                    break;
                                }
                                int a = fields(msg_content_bits, 301);
                                int b = fields(msg_content_bits, 302);
                                int p = b + p0;
                                double dx = res0 * std::pow(2.0, a);
                                for (int k = 0; k < np; k++) {
                                    int_fast64_t raw = ZDB001(msg_content_bits, p);
                                    if (raw == std::numeric_limits<int_fast64_t>::min()) {
                                        n_nan++;
                                    } else {
                                        double v = dx * (double)raw;
                                        if (n_vals == 0) { mn = mx = v; }
                                        mn = std::min(mn, v);
                                        mx = std::max(mx, v);
                                    }
                                    n_vals++;
                                }
                            }
                        }
                        fprintf(stderr, "ZM003 grid=%d sel=%d n_sat=%ld chains=%zu values=%ld nan=%ld min=%.4f max=%.4f TECU rem=%zu\n",
                                zdf105, sel, n_sat, chain_pts.size(), n_vals, n_nan, mn, mx,
                                msg_content_bits.size());
                        }
                    }
                } else if ((zdf002 == 3)) { // ZM004 && (metadata.md_gr != nullptr) && !metadata.grid_gr.empty()) {
                    // SSRZ Gridded Troposphere Correction Message (ZM004)
                    zdf050 = fields(msg_content_bits, 50);  // SSRZ 15 minutes time tag
                    auto zdf105 = fields(msg_content_bits, 105); // SSRZ Grid ID
                    auto zdf106 = fields(msg_content_bits, 106); // SSRZ Grid IOD
                    /* ZDB006: one ZDB005 per chain and per troposphere component.
                       ZDB005 = ZDF315 + ZDB002 (ZDF301, ZDF302, N x ZDB001).
                       ZDF315 (predictor) is only allowed with ZDF103==1 in the
                       grid; the GEPOS stream uses ZDF103==0, so only the plain
                       path occurs. */
                    if (!g_tropo_meta.valid ||
                        g_grid_chains.find(zdf105) == g_grid_chains.end()) {
                        fprintf(stderr, "ZM004: no tropo metadata or chains for grid %d\n", zdf105);
                    } else {
                        const std::vector<int>& chain_pts = g_grid_chains[zdf105];
                        for (size_t ci = 0; ci < g_tropo_meta.comps.size(); ci++) {
                            int p0 = g_tropo_meta.p0[ci];
                            double res0 = g_tropo_meta.res[ci];
                            std::vector<double> vals;
                            bool ok = true;
                            for (size_t ch = 0; ch < chain_pts.size() && ok; ch++) {
                                int np = chain_pts[ch];
                                int zdf315 = fields(msg_content_bits, 315); // predictor flag
                                if (zdf315 != 0) {
                                    fprintf(stderr, "ZM004: ZDF315=1 (predictor) not supported\n");
                                    ok = false;
                                    break;
                                }
                                int a = fields(msg_content_bits, 301);  // scale factor
                                int b = fields(msg_content_bits, 302);  // bin size
                                int p = b + p0;
                                double dx = res0 * std::pow(2.0, a);
                                for (int k = 0; k < np; k++) {
                                    int_fast64_t raw = ZDB001(msg_content_bits, p);
                                    if (raw == std::numeric_limits<int_fast64_t>::min()) {
                                        vals.push_back(std::numeric_limits<double>::quiet_NaN());
                                    } else {
                                        vals.push_back(dx * (double)raw);
                                    }
                                }
                            }
                            if (ok) {
                                double mn = 0, mx = 0, sum = 0;
                                size_t cnt = 0;
                                for (double v : vals) {
                                    if (std::isnan(v)) continue;
                                    if (cnt == 0) { mn = mx = v; }
                                    mn = std::min(mn, v);
                                    mx = std::max(mx, v);
                                    sum += v;
                                    cnt++;
                                }
                                fprintf(stderr, "ZM004 grid=%d t=%d comp=%c n=%zu min=%.5f max=%.5f mean=%.5f m\n",
                                        zdf105, zdf050, g_tropo_meta.comps[ci], vals.size(),
                                        mn, mx, cnt ? sum / cnt : 0.0);
                            }
                        }
                    }
                } else if ((zdf002 == 4)) { // ZM005 && (metadata.md_gr != nullptr) && haveReceivedLowRateMessage) {
                    // SSRZ Satellite dependent Regional Ionosphere Correction Message (ZM005)
                    zdf050 = fields(msg_content_bits, 50);  // SSRZ 15 minutes time tag
                    //auto zdf016 = fields(msg_content_bits, 16);  // Satellite Group List Bit Mask
                    // ZM005-1 -> ZDB008
                    // ZDB006
                    // dec_msg = IonoSatReg(msg_content, metadata, corrections);
                    /*if (dec_msg->no_lr == 0) {
                        //corrections.update_rsi(dec_msg);
                    } else {
                        dec_msg = nullptr;
                    }*/
                } else if ((zdf002 == 5)) { // ZM006 && (metadata.md_gr != nullptr)) {
                    // SSRZ Global VTEC Ionosphere Correction Message (ZM006)
                    zdf050 = fields(msg_content_bits, 50);  // SSRZ 15 minutes time tag
                    int zdf330 = fields(msg_content_bits, 330); // SSRZ VTEC flag
                    if (zdf330 == 0) {
                        /* Nachricht enthaelt keine gueltigen Werte. */
                        g_vtec.valid = false;
                        fprintf(stderr, "ZM006 t15=%d flag=0 (no valid VTEC)\n", zdf050);
                    } else if (!g_vtec_meta.valid) {
                        fprintf(stderr, "ZM006 t15=%d: no ZMB006 metadata, skipping\n", zdf050);
                    } else if (g_vtec_meta.tag == 4) {
                        fprintf(stderr, "ZM006 t15=%d: tag 4 (raw coefficients) not supported\n",
                                zdf050);
                    } else if (g_vtec_meta.enc_type != 1) {
                        fprintf(stderr, "ZM006 t15=%d: encoder type %d (not Rice), skipping\n",
                                zdf050, g_vtec_meta.enc_type);
                    } else {
                        int zdf331 = fields(msg_content_bits, 331); // bin size indicator
                        int p = 10 + zdf331;
                        g_vtec = ssrz_vtec_t{};
                        g_vtec.valid  = true;
                        g_vtec.t15    = zdf050;
                        g_vtec.epoch  = ssr_tow();
                        g_vtec.udint  = g_vtec_meta.udint;
                        g_vtec.res    = g_vtec_meta.res;
                        g_vtec.bin_p  = p;
                        g_vtec.n_vtec = g_vtec_meta.n_vtec;
                        g_vtec.n_layers = g_vtec_meta.n_layers;

                        long n_dec = 0, n_nan = 0;
                        for (int li = 0; li < g_vtec.n_layers; li++) {
                            ssrz_vtec_layer_t& l = g_vtec.layer[li];
                            l.hgt_km = g_vtec_meta.layer[li].hgt_km;
                            l.n_deg  = g_vtec_meta.layer[li].n_deg;
                            l.m_ord  = g_vtec_meta.layer[li].m_ord;
                            if (l.m_ord > l.n_deg) l.m_ord = l.n_deg;
                            int n_cos = (l.n_deg + 1) * (l.n_deg + 2) / 2 -
                                        (l.n_deg - l.m_ord) * (l.n_deg - l.m_ord + 1) / 2;
                            int n_sin = n_cos - (l.n_deg + 1);
                            for (int i = 0; i < n_cos; i++) {
                                int_fast64_t raw = ZDB062(msg_content_bits, p);
                                if (raw == std::numeric_limits<int_fast64_t>::min()) {
                                    l.cos_coeff.push_back(std::numeric_limits<double>::quiet_NaN());
                                    n_nan++;
                                } else {
                                    l.cos_coeff.push_back(g_vtec.res * (double)raw);
                                }
                                n_dec++;
                            }
                            for (int i = 0; i < n_sin; i++) {
                                int_fast64_t raw = ZDB062(msg_content_bits, p);
                                if (raw == std::numeric_limits<int_fast64_t>::min()) {
                                    l.sin_coeff.push_back(std::numeric_limits<double>::quiet_NaN());
                                    n_nan++;
                                } else {
                                    l.sin_coeff.push_back(g_vtec.res * (double)raw);
                                }
                                n_dec++;
                            }
                        }

                        /* Koeffizienten fuer die Gegenprobe (ssr_dec_test). */
                        FILE* fv = std::fopen("/tmp/ssr_vtec.csv", "w");
                        if (fv) {
                            std::fprintf(fv, "epoch_s,t15,layer,kind,idx,tecu\n");
                            for (int li = 0; li < g_vtec.n_layers; li++) {
                                const ssrz_vtec_layer_t& l = g_vtec.layer[li];
                                for (size_t i = 0; i < l.cos_coeff.size(); i++)
                                    std::fprintf(fv, "%d,%d,%d,C,%zu,%.6f\n",
                                                 g_vtec.epoch, g_vtec.t15, li, i,
                                                 l.cos_coeff[i]);
                                for (size_t i = 0; i < l.sin_coeff.size(); i++)
                                    std::fprintf(fv, "%d,%d,%d,S,%zu,%.6f\n",
                                                 g_vtec.epoch, g_vtec.t15, li, i,
                                                 l.sin_coeff[i]);
                            }
                            std::fclose(fv);
                        }

                        double c00 = g_vtec.layer[0].cos_coeff.empty()
                                         ? 0.0 : g_vtec.layer[0].cos_coeff[0];
                        fprintf(stderr, "ZM006 t15=%d p=%d res=%.6f layers=%d coeff=%ld "
                                        "nan=%ld C00(l0)=%.4f TECU rem=%zu\n",
                                zdf050, p, g_vtec.res, g_vtec.n_layers, n_dec, n_nan,
                                c00, msg_content_bits.size());
                        if (g_vtec.n_vtec > 0 && n_dec != g_vtec.n_vtec) {
                            fprintf(stderr, "ZM006: decoded %ld coefficients, metadata says %d\n",
                                    n_dec, g_vtec.n_vtec);
                        }
                    }
                } else if ((zdf002 == 6)) { // && (metadata.md_gr != nullptr)) {
                    // SSRZ Regional Troposphere Correction Message (ZM007)
                    zdf050 = fields(msg_content_bits, 50);
                    // ZM007-2
                    // ZM007-3
                    // dec_msg = TropoReg(msg_content, metadata, corrections);
                    // corrections.update_rt(dec_msg);
                } else if ((zdf002 == 7)) { // && (metadata.md_gr != nullptr)) {
                    // SSRZ QIX Bias Correction Message (ZM008)
                    auto zdf320 = fields(msg_content_bits, 320); // SSRZ QIX metadata flag
                    // dec_msg = QixBias(msg_content, metadata);
                    // corrections.update_qix(dec_msg);
                } else if ((zdf002 == 8)) { // && (metadata.md_gr != nullptr)) {
                    // SSRZ Time Tag Message (ZM009)
                    auto zdf230 = fields(msg_content_bits, 230); // SSRZ Time Tag Definition
                    if (zdf230 == 0) {
                        auto zdf231 = fields(msg_content_bits, 231); // SSRZ 1hour - 30seconds Time Tag
                    } else if (zdf230 == 1) {
                        auto zdf232 = fields(msg_content_bits, 232); // SSRZ 1hour - 5seconds Time Tag
                    } else if (zdf230 == 2) {
                        auto zdf050 = fields(msg_content_bits, 50);  // SSRZ 15 minutes time tag
                    } else if (zdf230 == 3) {
                        auto zdf233 = fields(msg_content_bits, 233); // SSRZ 1hour - 1second Time Tag
                    } else if (zdf230 == 4) {
                        auto zdf234 = fields(msg_content_bits, 234); // SSRZ 1day - 1second Time Tag
                    } else if (zdf230 == 6) {
                        auto zdf051 = fields(msg_content_bits, 51);  // GPS week number
                        fprintf(stderr, "ZM009 ZDF230=%d ZDF051=%d (GPS week number)\n", zdf230,zdf051);
                    }
                    if (zdf230 == 5 || zdf230 == 6 )  {
                        auto zdf052 = fields(msg_content_bits, 52);  // GPS epoch time
                        g_gps_tow = zdf052;
                        fprintf(stderr, "ZM009 ZDF052=%d (GPS epoch time)\n", zdf052);
                    } else {
                        std::cerr << "Error: Unsupported ZDF230 value: " << zdf230 << std::endl;
                    }
                    // *TBD* corrections.update_tt(dec_msg); // dec_msg = TimeTag(msg_content, metadata);
                } else if (zdf002 == 9) {
                    // SSRZ Stream Identification Message (ZM010) **rarely seen**
                    auto zdf340 = fields(msg_content_bits, 340); // SSRZ Stream ID Message Version
                    auto zdf343 = fields(msg_content_bits, 343); // SSRZ Provider ID
                    auto zdf344 = fields(msg_content_bits, 344); // SSRZ Stream ID
                    auto zdf342 = fields(msg_content_bits, 342); // SSRZ Stream Identification Message Block Tag
                    // ZM010-X
                    // dec_msg = MetaSatGroup(msg_content, metadata);
                    // metadata.update_sat_gr(dec_msg);
                } else if (zdf002 == 10) {
                    // SSRZ Satellite Group Definition Message (ZM011)
                    MetaSatGroup(msg_content_bits, Metadata); // Handle ZM011-1 & ZM011-3
                    // TBD: self.metadata.update(sat_gr=self.dec_msg) ?
                } else if (zdf002 == 11) {
                    // SSRZ Metadata Message (ZM012) **rarely seen**
                    auto zdf005 = fields(msg_content_bits, 5);   // SSRZ Metadata IOD
                    MetaMsg(msg_content_bits);                   // ZMB012 (ZMB004 decoded)
                    // ZMB012
                    // dec_msg = MetaMsg(msg_content, metadata);
                    // metadata.update_md_gr(dec_msg);
                } else if (zdf002 == 12) {
                    // SSRZ Grid Definition Message (ZM013) **very frequently seen**
                    // MetaGrid(msg_content, unpacked_bits, self.metadata)
                    MetaGrid(msg_content_bits, Metadata); // Handle ZMB013
                    // self.metadata.update(grid_gr=self.dec_msg)

                    //auto zdf020 = fields(msg_content_bits, 20); // Grid Definition Tag

                    // ZMB013

                    // self.dec_msg = MetaGrid(msg_content, unpacked_bits, self.metadata)
                    // self.metadata.update(grid_gr=self.dec_msg)
                    // dec_msg = MetaGrid(msg_content, metadata);
                    // metadata.update_grid_gr(dec_msg);

                } else if (zdf002 == 23) { // New in SSRZ v1.1.3 SSRZ Leap Second Message -> Chapter 9.6
                    // SSRZ Leap Second Message (ZM024)
                    auto zdf020 = fields(msg_content_bits, 20); // Metadata Message Tag
                    if (zdf020 == 1) { // ZMB024-1
                        auto zdf250 = fields(msg_content_bits, 250); // Years since 2023
                        auto zdf251 = fields(msg_content_bits, 251); // Month
                        auto zdf252 = fields(msg_content_bits, 252); // Leap seconds until change +/-7
                        auto zdf254 = fields(msg_content_bits, 254); // Leap second change        +/-1
                        std::cout << "ZM024 SSRZ Leap Second Message: Year=" << (2023 + zdf250)
                                  << ", Month=" << zdf251
                                  << ", Leap Seconds until change=" << zdf252
                                  << ", Leap Second Change=" << zdf254 << std::endl;
                    }
                } else {
                    //dec_msg = nullptr;
                    fprintf(stderr, "ssrz_listener: Unsupported SSRZ Message Type ZDF002=%d Bits[%ld]=", zdf002,msg_content_bits.size());
                    ssrz_msg_type = "Unknown<" + std::to_string(zdf002) + ">";
                    for (const auto& bit : msg_content_bits) {
                        std::cout << static_cast<int>(bit);
                    }
                    std::cout << std::endl;
                    exit(1);
                }

                // Debug: Print the remaining bits in msg_content_bits
                if (msg_content_bits.size() >=0 && ssrz_msg_type == "ZM013") {
                    fprintf(stderr, "-> %ld bits remaining = ", msg_content_bits.size());
                    for (const auto& bit : msg_content_bits) {
                        std::cout << static_cast<int>(bit);
                    }
                    std::cout << std::endl;
                }
              //fprintf(stderr, " ✓ ZERO remaining bits (after %s) ✓\n", ssrz_msg_type.c_str());
                // Maintain statistics for SSRZ message types
                // ssrz_stats is already declared as static outside the loop
                ssrz_stats[ssrz_msg_type].first += 1; // Increment message count
                ssrz_stats[ssrz_msg_type].second += msg_content.size(); // Add message size to total bytes

                // Debug: Log the raw message content
                /* std::cout << "SSRZ: Raw Message Content: ";
                for (const auto& byte : msg_content) {
                    std::cout << std::hex << std::setw(2) << std::setfill('0')
                              << static_cast<int>(byte) << " ";
                }
                std::cout << std::dec << std::endl;*/

                // Move to the next message
                ii += 6 + msg_len;
            } else {
                // Debug: Log CRC validation failure
                std::cout << "Debug: CRC check failed for message at index " << ii
                             << " of " << buffer.size() << std::endl;

                // Invalid CRC, skip to the next byte
                ++ii;
            }
        } else {
            // No preamble found, move to the next byte
            ++ii;
        }
    }

    // Print the content of unique_coordinates
    /*std::cout << "DBG Unique Coordinates:" << std::endl;
    for (const auto& coord : unique_coordinates) {
        std::cout << "Lat: " << coord[0] << ", Lon: " << coord[1] << ", Hgt: " << coord[2] << std::endl;
    }*/


    // Print statistics sorted by occurrence (descending)
    /*std::vector<std::pair<std::string, std::pair<int, size_t>>> sorted_stats(ssrz_stats.begin(), ssrz_stats.end());
    std::sort(sorted_stats.begin(), sorted_stats.end(), [](const std::pair<std::string, std::pair<int, size_t>>& a, const std::pair<std::string, std::pair<int, size_t>>& b) {
        return a.second.first > b.second.first; // Sort by message count in descending order
    });

    std::cout << "SSRZ Statistics (sorted by occurrence):" << std::endl;
    for (const auto& stat : sorted_stats) {
        std::cout << "  Type: " << stat.first
                    << ", Count: " << stat.second.first
                    << ", Bytes: " << stat.second.second << std::endl;
    }*/


    // Beispiel: d30008|ff|e474|a44fc0a4012a|d30025|ffa735|79ea1ccd5359680636123c277b0e25c5ea7f45c3900a96a752c839c75fc27976984b571809d300f2ffa7b57210555555433e0ff0102d1fcb671808300555555431a6e913cf0424787503719d0d8ab6a8
    //                          1 2 3 4 5 6 7 8 |    37         1 2 3 4 5 6 7 8 9101112131415161718192021222324252627282930313233334353637|
    //           d30008ff|a7ee|e474a4c0409ae7ad| d30022
    // Open the file in append mode
    /*std::ofstream outfile("ssrz.out", std::ios::binary | std::ios::app);
    if (!outfile) {
        std::cerr << "Error: Unable to open ssrz.out for writing." << std::endl;
        return;
    }

    // Write the buffer to the file
    outfile.write(reinterpret_cast<const char*>(buffer.data()), buffer.size());

    // Close the file
    outfile.close();*/

    // Hexdump des Buffers ausgeben
    /* std::cout << "Hexdump: ";
    for (const auto& byte : buffer) {
        std::cout << std::hex << std::setw(2) << std::setfill('0') << static_cast<int>(byte);
    }
    std::cout << std::dec << std::endl;  // Zurück zu dezimaler Ausgabe
    fprintf(stderr, "ssrz_listener::out[%ld]\n",buffer.size()); */
    // Gedrosselte Statistik (alle 5 s): Aktivitaet + erkannte SSRZ-Blocktypen
    static auto last_report = std::chrono::steady_clock::now();
    static long n_frames = 0;
    static long n_bytes  = 0;
    n_frames++;
    n_bytes += (long)buffer.size();
    auto now = std::chrono::steady_clock::now();
    if (std::chrono::duration_cast<std::chrono::seconds>(now - last_report).count() >= 5) {
        last_report = now;
        std::cout << "[SSRZ] frames=" << n_frames << " bytes=" << n_bytes << " types:";
        for (const auto &kv : ssrz_stats) {
            std::cout << " " << kv.first << "=" << kv.second.first;
        }
        std::cout << std::endl;
    }

    buffer.erase(buffer.begin(), buffer.end() );

}
/*
ssrz_listener::in[472]
Hexdump:
        d30008|ff|a7|eee57d19b9406e5d4f
        d30026|ff|a7|1e59e36cc4b6a9c6288974c634d562494bc288119bd47a463030e01f85ee38de97a0e14029688c35ae0080ecec0000000000000000000000000000000000000000000000000000000000000000000000c0ecec563518026568f9745a54c00eee51
        d3003d|ff|a7|f901898d0e05f3c15196e1c3c0af34c4e13ac3094ee3cd29e1a450114080c0f8fd
        d30012|ff|a7|f80087900101848f983c80080c247cc0f7ffbf
        d300e8|ff|a7|f880202039000502802ff000008109a800780ff00555555528c8ff0018020202ff00000017900000440000c00000000900000040000000e400800000008000000020000000800001fc00c0f8fdf8fff8fefffffcd0482040f8fef000000000000000000000fcfffefffefffefcfefefffdfffefefe4000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000c0ecececec47b742638d6ac3d997b089183dd3a434f6c5c0eeb78fe6787dddcd0084a1f97443f59cc286e77a066dcf5ae1a65a74b6fcc6a146728521283e7508e91ca8312c9146295229e0109843549e98a424ae5c5235208089dcf1
        d30136|ff|a7|9e0c1186efe52917 [...next data package to be expected from tdc datahandler stream ...]

Hexdump-Extrakt aus FRA1060i.ssz:
        d30008|ff|a7|eee32d1c364062a6ba
        d30017|ff|a7|f80087f80204048293c01cc1fe00810120a4f00730eb5407

*/
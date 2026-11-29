// ssrzrcv.cpp
/*
 *    Copyright (C) 2024 by Stefan Juhl
 *
 *    This file is for the extension of the DAB-library of Jan van Katwijk
 *
 */
#include <iostream>
#include <vector>
#include <mutex>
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
        {  5, { 2, 2, 0 }}, // ZDF005 SSRZ Metadata IOD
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
        { 47, { 99      }}, // ZDF047 SSRZ Parameter List Bit Mask (n0 set by context)
        { 48, { 3       }}, // ZDF048 SSRZ IOD of Broadcast Ephemeris
        { 50, {10, 0, 0 }}, // ZDF050 SSRZ 15 minutes time tag
        { 51, {12       }}, // ZDF051 GPS week number
        { 52, {20       }}, // ZDF052 GPS epoch time
        { 91, { 4, 0    }}, // ZDF091 Number of Grids
        { 92, { 2, 1, 0 }}, // ZDF092 Order indicator of the grid point
        { 93, { 8       }}, // ZDF093 Intenger part of the coordinate resolution
        { 94, { 4, 0    }}, // ZDF094 Number of Chains
        { 95, { 5, 0    }}, // ZDF095 Number of Grid Points per Chain
        { 96, { 4, 0    }}, // ZDF096 Grid Bin Size Parameter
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
        {301, { 2, 0    }}, // ZDF301 SSRZ Rice Scale Factor Indicator
        {302, { 2, 0    }}, // ZDF302 SSRZ Rice Bin Size Indicator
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
    int int_val     = 0;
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
        int_val += std::stoi(test_to_check.substr(test_to_check.size() - delta), nullptr, 2);

        if (test_to_check.substr(test_to_check.size() - delta) != fail || db == -1) break; // Exit if within first n0 bits or db is -1

        index += bits_to_add;
        if (n_max == 0 || delta < n_max) {
            delta += db;
        }
        bits_to_add = delta;
        fail = std::string(delta, '1');
    }

    // Remove the processed bits from the input vector
    if (field_type != 0) bits.erase(bits.begin(), bits.begin() + index + bits_to_add);

    // If the value is signed and the most significant bit is set, adjust for two's complement
    if (is_signed && (int_val & (1 << (delta - 1)))) { // bits_to_extract
        int_val -= (1 << delta);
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
            fprintf(stderr, "DBG: ZDF%03d=%d PC(%d,%d,%d)->%s\n", field_type, int_val, n0, db, n_max, unpacked_bits.c_str());
        } else {
            fprintf(stderr, "DBG: ZDF%03d=%d bit(%d)->%s\n", field_type, int_val, std::abs(n0), unpacked_bits.c_str());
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

/**
 * @brief Decodes Satellite Group Definition blocks based on the provided block type and bitstream.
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
        fprintf(stderr, "DBG: Decoding in LIST mode\n");
        /* TB UPDATED! for (int i = 0; i < n_systems; ++i) { // NG,GNSS
            auto zdf015 = fields(bits, 15, zdf013[i]); // ZDF015 SSRZ High Rate Satellite Group List Bit Mask (n0 set by ZDF011 / ZDF012)
            fprintf(stderr, "DBG: ZDF015[%d]=%d\n", i, zdf015);
        }*/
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
            for (int i = 0; i < N_G_LR; ++i) {
                auto navSysInfo = ZDB017(bits);
                updateNavSysInfo(true, navSysInfo, N_G_LR);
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
                for (int j = 0; i < zdf094; ++i) {   // ZDB010 Decode Grid Point Definition block
                    int zdf095 = fields(bits, 95);   // ZDF095 Number of Grid Points per Chain = Npts/chain PC[5,0]
                    int zdf096 = fields(bits, 96);   // ZDF096 Grid Bin Size Parameter "p"                  PC[4,0]
                    std::vector<std::tuple<int_fast64_t, int_fast64_t, bool, bool, bool, bool, int,int,int,int, bool>> chain_point_par(zdf095 >> 1);
                    int dnu = fields(bits, 0,1); // Dummy read for alignment?
                    fprintf(stderr, "ZDB10 Predictor=%d ", dnu);
                    auto lat = ZDB001(bits, zdf096,true);
                    auto lon = ZDB001(bits, zdf096,true);
                    chain_point_par[0] = {lat,lon, false, false, false, false, -1,-1,-1,-1,false};
                    // ZDB010 p0=21 res=1.4e-07 lat0=0.91880138 lon0=0.16068108 n_pts=12
                    fprintf(stderr, "ZDB10 GridID=%d Npts/ch=%d p_r1=%d dx=%.5f lat0=%6ld->%.5f° lon0=%6ld->%2.5f°\n",
                                               zdf105, zdf095, zdf096, dx0*1000, lat, (REF_LAT_DEG + lat * dx0) * 180/M_PI, lon,(REF_LON_DEG+lon*dx0)*180/M_PI  );
                    //fprintf(stderr, "ZDB10 latbin=%s\n", std::bitset<31>(chkbits).to_string().c_str() );
                    // ZDF096 PC[4,0] Grid Bin Size Parameter | ZDF301 Scale Factor Indicator PC[2,0]? | ZDF302 Bin Size Indicator PC[2,0]?
                    int zdf315     = fields(bits, 315);  // Actually, it's unclear if this is ZDF315 SSRZ Predictor Flag
                    /* This flag indicates which subsequent SSRZ Rice Block is present.
                       0: one SSRZ Rice Block containing 𝑁pts/chain encoded values follow.
                       1: two SSRZ Rice Block with 1 and 𝑁pts/chain - 1 encoded values, respectively, follow.
                       This flag is only allowed to 1 if the ZDF103 in the corresponding Compressed Chain Block (ZDB010) is 1
                       and the Predictor Point Indicator Block ZDB011 is present.
                       ! The scale factor Indicator a is an unsigned intenger value !
                       ! Th Bin Size Indicator b is an unsigned intenger value      !
                    */
                    int gridbits       = (zdf095 >> 1) -1;           // The amount of set bits seems to correlate to the bit size of zdf096_pc?
                    uint32_t zdf096_pc = fields(bits,999, gridbits); // ZDF096 PC Grid Bin Size Parameter for chain points for Npts/chain
                    int zdf096_std     = (zdf315 << 3) | ((zdf096_pc >> (gridbits - 3)) & 0x07); // Corrected reconstruction of zdf096_std
                    //int zdf096_std    = fields(bits, 96); // Corrected reconstruction of zdf096_std
                    int dxc = dx0;  //(1 << zdf301) * dx *0 +1;
                    int zdf302 = CntBitSet(zdf096_pc, zdf105); // Count set bits in the masked value
                    fprintf(stderr,"ZDB10 Grid=%d Npts/ch=%d p_r1=%d p_ch(zdf096)=%d gridbits=%d > p_rb(calc)=%d\n",
                                           zdf105,    zdf095, zdf096,zdf096_std, gridbits, zdf302 );

                    for (size_t k = 1; k < chain_point_par.size(); ++k) { // Update chain_point_par structure with bit flags
                        // lat += ZDB001(bits, zdf302); // ΔLat
                        // lon += ZDB001(bits, zdf302); // ΔLon
                        std::get<0>(chain_point_par[k]) = ZDB001(bits, zdf302); // dLat
                        std::get<1>(chain_point_par[k]) = ZDB001(bits, zdf302); // dLon
                        //fprintf(stderr, "ZDB10 Chain Point Mystery Bit =%d %d\n",(zdf096_pc >> (chain_point_par.size() - 1 - k)) & 0x01,(chain_point_par.size() - 1 - k));
                        std::get<10>(chain_point_par[k]) = (zdf096_pc >> (chain_point_par.size() - 1 - k)) & 0x01;
                        //fprintf(stderr, "ZDB10 Chain Point %d -> dLat=%ld dLon=%ld\n", k, std::get<0>(chain_point_par[k]), std::get<1>(chain_point_par[k]));
                    }
                    /* "The SSRZ Compressed Chain Block provides six(?) parameters for the third and each subsequent point (ds, 𝑑𝑠):
                        - Use Baseline Flag      (ZDF095? -> zdf097),
                        - Point Position Flag    (ZDF096? -> zdf098),
                        - Add Baseline Left Flag (ZDF097? -> zdf099), and
                        - Add Baseline Right Flag(ZDF098? -> zdf100)."
                    */
                    auto zdf097 = fields(bits, 97, (zdf095 >> 1) - 2);   // ZDF097 Use Baseline Flag
                    auto zdf098 = fields(bits, 98, (zdf095 >> 1) - 2);   // ZDF098 Point Position Flag
                    auto zdf099 = fields(bits, 99, (zdf095 >> 1) - 2);   // ZDF099 Add Baseline Left Flag
                    auto zdf100 = fields(bits,100, (zdf095 >> 1) - 2);   // ZDF100 Add Baseline Right Flag
                    for (size_t k = 2; k < chain_point_par.size(); ++k) { // Update chain_point_par structure with bit flags
                        std::get<2>(chain_point_par[k]) = (zdf097 >> (chain_point_par.size() - 1 - k)) & 0x01;
                        std::get<3>(chain_point_par[k]) = (zdf098 >> (chain_point_par.size() - 1 - k)) & 0x01;
                        std::get<4>(chain_point_par[k]) = (zdf099 >> (chain_point_par.size() - 1 - k)) & 0x01;
                        std::get<5>(chain_point_par[k]) = (zdf100 >> (chain_point_par.size() - 1 - k)) & 0x01;
                    }
                    // Print a nicely formatted table header
                    fprintf(stderr, "\n%-2s %-6s %-9s %-6s %-9s %-2s %-2s %-2s %-2s %-2s\n",
                                "NO", "dLat", "Lat", "dLon", "Lon", "B", "P", "L", "R", "?");
                    fprintf(stderr, "%-2s %-6s %-9s %-6s %-9s %-2s %-2s %-2s %-2s %-2s\n",
                            "--", "------", "---------", "------", "---------", "-", "-", "-", "-", "-");

                    // Print each chain point in a table row -> MakeGrid(r1, r2, ss, ds, b_flag_list, p_flag_list, l_flag_list, r_flag_list, res)
                    // ... compressed chain block with main objects: n_pts, lat, lon, hgt. Lat, lon, hgt
                    // are ellipsoidal coordinates described as vectors with n_pts components
                    for (size_t k = 0; k < chain_point_par.size(); ++k) {
                        fprintf(stderr, "%-02zu %+06ld %+06f %+06ld %+06f %-2s %-2s %-2s %-2s %-2s\n",
                                k + 1,
                                std::get<0>(chain_point_par[k]), (k == 0 ? dx0 : dx0 * std::get<0>(chain_point_par[k])),
                                std::get<1>(chain_point_par[k]), (k == 0 ? dx0 : dx0 * std::get<1>(chain_point_par[k])),
                                k < 2 ? "-" : (std::get<2>(chain_point_par[k]) ? "Y" : "N"),
                                k < 2 ? "-" : (std::get<3>(chain_point_par[k]) ? "Y" : "N"),
                                k < 2 ? "-" : (std::get<4>(chain_point_par[k]) ? "Y" : "N"),
                                k < 2 ? "-" : (std::get<5>(chain_point_par[k]) ? "Y" : "N"),
                                k < 1 ? "-" : (std::get<10>(chain_point_par[k]) ? "Y" : "N"));
                    }

                    if (gd_tag == 3) {
                        zdf101 = fields(bits,101);   // ZDF101 Height Flag "hgt_flag"
                        if (zdf101 == 1) {
                            zdf102 = fields(bits,102); // ZDF102 Grid Point Height resolution "hgt_res"
                        }
                        fprintf(stderr, "ZDB010 gd_tag=%d GridID=%d Height Flag(zdf101)=%d%s\n", gd_tag, zdf105, zdf101, zdf101 > 0 ? (" Grid point height res(zdf102)=" + std::to_string(zdf102) + "m").c_str() : "");
                        if (zdf101 >= 2) return;
                    }

                    // ZDB001 Height differences of chain points
                    if ((gd_tag == 3 && zdf101 == 1) || (gd_tag == 4 && zdf102 > 0)) {
                        int zdf096_h0 = fields(bits, 96);  // ZDF096 Grid Bin Size Parameter
                        int h1=-1,h0 = zdf102 * ZDB001(bits, zdf096_h0);   // ZDB001 Height of first chain point
                        std::get<6>(chain_point_par[0]) = h0;
                        auto zdf096_dh = fields(bits, 96);  // ZDF096 Grid Bin Size Parameter
                        fprintf(stderr, "ZDB010 Height of first chain point (h0)=%dm res=%d p_h0=%d p_dh=%d\n", h0, zdf102, zdf096_h0, zdf096_dh);
                        for (int k = 0; k < (zdf095 >> 1) - 1; ++k) {
                            h0 += zdf102 * ZDB001(bits, zdf096_dh);
                            std::get<6>(chain_point_par[k + 1]) = h0;
                        }
                        fprintf(stderr, "ZDB010 Δh of chain points = [");
                        for (size_t k = 1; k < chain_point_par.size(); ++k) {
                            fprintf(stderr, "%d ", std::get<6>(chain_point_par[k]));
                        }
                        fprintf(stderr, "]\n");
                    }

                    /* Reconstruct the lat, lon points of the chain
                    std::vector<double> latv = {dx0 * std::get<0>(chain_point_par[0]), dx0 * std::get<0>(chain_point_par[1])};
                    std::vector<double> lonv = {dx0 * std::get<1>(chain_point_par[0]), dx0 * std::get<1>(chain_point_par[1])};
                    size_t kk = 0; // index defining the baseline to use
                    std::vector<std::pair<double, double>> r1_list = {{latv[0], lonv[0]}};
                    std::vector<std::pair<double, double>> r2_list = {{latv[1], lonv[1]}};

                    fprintf(stderr, "Initial Baselines:\n");
                    fprintf(stderr, "r1: (%f, %f)\n", latv[0], lonv[0]);
                    fprintf(stderr, "r2: (%f, %f)\n", latv[1], lonv[1]);*/

                    // INTEGRATE!
                    // Initial points r1 and r2
                    //double res = dx0; // 1.4e-07;
                    /*std::array<double, 2> r1 = {0.91880138, 0.16068108};
                    std::array<double, 2> r2 = {0.91247996, 0.15554532};*/

                    // lat0=-10924->-0.030587, lon0=-6020->-0.016856
                    //DBG MAKEGRID r1=[-0.96043808 -0.52927840] r2=[-0.97723080 -0.59416336]

                    double factor = -0.1;
                    std::array<double, 2> r1 = {factor * dx0 * std::get<0>(chain_point_par[0]), factor * dx0 * std::get<1>(chain_point_par[0])};
                    std::array<double, 2> r2 = {factor * dx0 * (std::get<0>(chain_point_par[0]) + std::get<0>(chain_point_par[1])),
                                                factor * dx0 * (std::get<1>(chain_point_par[0]) + std::get<1>(chain_point_par[1]))};
                    /*fprintf(stderr,"ZDB10 lat0=%d -> %f lon0=%d -> %f dx0=%f/1000\n", std::get<0>(chain_point_par[0]), dx0*std::get<0>(chain_point_par[0]),
                                                                               std::get<1>(chain_point_par[0]), dx0*std::get<1>(chain_point_par[0]), dx0*1000);

                    fprintf(stderr,"ZDB10 lat1=%d -> %f lon1=%d -> %f dx0=%f/1000\n", std::get<0>(chain_point_par[1]), dx0*std::get<0>(chain_point_par[1]),
                                                                               std::get<1>(chain_point_par[1]), dx0*std::get<1>(chain_point_par[1]), dx0*1000);
                    std::cout << "ZDB10 r1: [" << r1[0] << ", " << r1[1] << "]" << std::endl;
                    std::cout << "ZDB10 r2: [" << r2[0] << ", " << r2[1] << "]" << std::endl;*/

                    // ss array
                    /*std::vector<double> ss = {
                        -0.00100058, 0.00086352, 0.00486458, 0.00789684, -0.00041006,
                        0.00057302, 0.00274078, -0.0016954, -0.00319998, 0.00632814
                    };
                    // ds array
                    std::vector<double> ds = {
                        1.17460e-04, -1.43864e-03, -2.26590e-03, 9.66000e-06, -3.86862e-03,
                        -1.74650e-03, -6.29440e-04, 8.17180e-04, -1.52474e-03, 1.03264e-03
                    };*/
                    std::vector<double> ss;
                    std::vector<double> ds;
                    for (size_t n = 2; n < chain_point_par.size(); ++n) {
                        double dlat = factor * dx0 * std::get<0>(chain_point_par[n]);
                        double dlon = factor * dx0 * std::get<1>(chain_point_par[n]);
                        ss.push_back(dlat);
                        ds.push_back(dlon);
                    }
                    /*fprintf(stderr, "DBG MAKEGRID n=%d/%d ss=[", (int)ss.size(),chain_point_par.size());
                    for (const auto& val : ss) { fprintf(stderr, "%+e ", val); }
                    fprintf(stderr, "]\n");
                    fprintf(stderr, "DBG MAKEGRID ds=[");
                    for (const auto& val : ds) { fprintf(stderr, "%+e ", val); }
                    fprintf(stderr, "]\n");*/

                    // Height data (ellipsoidal heights in meters)
                    /*std::vector<double> heights = {
                        45.2, 42.1, 48.5, 40.3, 50.1, 43.7,
                        52.3, 46.8, 49.2, 38.5, 41.9, 44.6
                    };*/
                    std::vector<double> heights;
                    for (const auto& point : chain_point_par) {
                        heights.push_back(std::get<6>(point));
                    }

                    // Flags
                    /* std::vector<int> bfl = {1, 1, 0, 1, 0, 0, 0, 0, 0, 1};  // use_base_flag
                    std::vector<int> pfl = {0, 1, 1, 1, 1, 1, 1, 1, 1, 1};  // pos_flag
                    std::vector<int> left = {1, 1, 0, 0, 0, 0, 0, 1, 0, 0};  // add_left_flag
                    std::vector<int> right = {1, 0, 0, 0, 1, 1, 0, 0, 0, 0}; // add_right_flag */
                    std::vector<int> bfl, pfl, left, right;
                    for (size_t n = 2; n < chain_point_par.size(); ++n) {
                        bfl.push_back(std::get<2>(chain_point_par[n]) ? 1 : 0);
                        pfl.push_back(std::get<3>(chain_point_par[n]) ? 1 : 0);
                        left.push_back(std::get<4>(chain_point_par[n]) ? 1 : 0);
                        right.push_back(std::get<5>(chain_point_par[n]) ? 1 : 0);
                    }

                    /*std::cout << "DBG MAKEGRID r1=[" << r1[0] << " " << r1[1] << "] "
                            << "r2=[" << r2[0] << " " << r2[1] << "]" << std::endl;*/

                    // Create MakeGrid instance
                    MakeGrid grid(r1, r2, ss, ds, bfl, pfl, left, right, heights);

                    // Print results
                    //grid.print_results();
                    //export_to_geojson(grid, "grid_demo.geojson");
                    export_to_geojson_3d(grid, "ssrz_gridID_" + std::to_string(zdf105) + ".geojson");



                    /* ZDB011 SSRZ Predictor Point Indicator Block 3x ZDF104[PC2,0] 7.2.11
                       The SSRZ Predictor Point Indicator Block provides the indices 𝑎, 𝑏, 𝑐 of the three grid points
                       (in a chain) that are used in the gridded data predictor algorithm. Due to the iterative
                       representation/encoding of a chain these indices are mostly close to the index of the current point 𝑖.
                       For this reason, the differences 𝛿𝑎, 𝛿𝑏, 𝛿𝑐 between the indices 𝑎, 𝑏, 𝑐 and 𝑖 are transmitted */
                    auto zdf103 = fields(bits,103);   // ZDF103 Gridded Data Predictor Points Flag
                    fprintf(stderr, "ZDB010 Gridded Data Predictor Points Flag(zdf103)=%d\n", zdf103);
                    if (zdf103 == 1) { // Nur im Grid 13?
                        for (int k = 1; k < (zdf095>>1)-1; ++k) {
                            auto zdf104a = fields(bits,104); // ZDF104 Predictor Point Indicator δa
                            auto zdf104b = fields(bits,104); // ZDF104 Predictor Point Indicator δb
                            auto zdf104c = fields(bits,104); // ZDF104 Predictor Point Indicator δc
                            std::get<7>(chain_point_par[k+1]) = zdf104a;
                            std::get<8>(chain_point_par[k+1]) = zdf104b;
                            std::get<9>(chain_point_par[k+1]) = zdf104c;
                            fprintf(stderr, "ZDB011 Predictor Point Indicator %02d: δa,δb,δc=[%d,%d,%d]\n", k, zdf104a, zdf104b, zdf104c);
                        }
                    }
                    //if (zdf105 == 1 || zdf105 == 2 || zdf105 == 3 || zdf105 == 4) {
                    fprintf(stderr, "ZDB010 Grid ID=%d Npts/chain=%d zdf302=%d zdf096=%d zdf096a=%d", zdf105, zdf095 >> 1, zdf302, zdf096, zdf096a);
                    return;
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
                if (msg_type != 4090) {
                    std::cerr << "Error: RTCM message type " << msg_type << " not supported." << std::endl;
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
                    //auto zdf016 = fields(msg_content_bits, 16);  // Satellite Group List Bit Mask
                    // ZMD001-1 > ZDB003 + ZDB003
                                        // dec_msg = CorrHr(msg_content, metadata, corrections);
                    /* if (dec_msg && dec_msg->no_lr == 0) {
                        // corrections.update_hr(dec_msg);
                    } else {
                        dec_msg = nullptr;
                    }*/
                } else if ((zdf002 == 1)) { // ZM002 && (metadata.md_gr != nullptr)) {
                    // SSRZ Low Rate Correction Message (ZM002)
                    zdf050 = fields(msg_content_bits, 50);  // SSRZ 15 minutes time tag
                    auto zdf005 = fields(msg_content_bits, 5);   // SSRZ Metadata IOD
                    auto zdf006 = fields(msg_content_bits, 6);   // SSRZ Metadata Announcement Bit
                    zdf050 = fields(msg_content_bits, 50);  // SSRZ 15 minutes time tag
                    //auto zdf016 = fields(msg_content_bits, 16);  // Satellite Group List Bit Mask
                    //auto zdf018 = fields(msg_content_bits, 18);  // Satellite Bit Mask
                    //auto zdf309 = fields(msg_content_bits, 309); // SSRZ BE IOD
                    // ZDB003 ...

                    // dec_msg = CorrLr(msg_content, metadata);
                    // corrections.update_lr(dec_msg);
                    haveReceivedLowRateMessage = true;
                } else if ((zdf002 == 2)) { // ZM003 && (metadata.md_gr != nullptr) && !metadata.grid_gr.empty() && haveReceivedLowRateMessage) {
                    // SSRZ Gridded Ionosphere Correction Message (ZM003)
                    zdf050 = fields(msg_content_bits, 50);  // SSRZ 15 minutes time tag
                    auto zdf105 = fields(msg_content_bits, 105); // SSRZ Grid ID
                    auto zdf106 = fields(msg_content_bits, 106); // SSRZ Grid IOD
                    //auto zdf016 = fields(msg_content_bits, 16);  // Satellite Group List Bit Mask
                    // ZDB006
                    // dec_msg = IonoGrid(msg_content, metadata, corrections);
                    /*if (dec_msg->no_lr == 0) {
                        // corrections.update_gri(dec_msg);
                    } else {
                        dec_msg = nullptr;
                    }*/
                } else if ((zdf002 == 3)) { // ZM004 && (metadata.md_gr != nullptr) && !metadata.grid_gr.empty()) {
                    // SSRZ Gridded Troposphere Correction Message (ZM004)
                    zdf050 = fields(msg_content_bits, 50);  // SSRZ 15 minutes time tag
                    auto zdf105 = fields(msg_content_bits, 105); // SSRZ Grid ID
                    auto zdf106 = fields(msg_content_bits, 106); // SSRZ Grid IOD
                    // ZDB006
                    // dec_msg = TropoGrid(msg_content, metadata);
                    // corrections.update_grt(dec_msg);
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
                    auto zdf330 = fields(msg_content_bits, 330); // SSRZ VTEC flag
                    auto zdf331 = fields(msg_content_bits, 331); // SSRZ Global VTEC bin size indicator
                    // ZDB062 SSRZ Global VTEC Rice-encoded integer values
                    // dec_msg = IonoGloVtec(msg_content, metadata, corrections);
                    // corrections.update_gvi(dec_msg);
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
// Offline-Decoder fuer reine RTCM3-Frame-Dateien (z. B. aus
// 20250415-flo-advrtkppp-dab.bin). Ruft ssrz_listener frame-weise auf,
// mit 8-Byte-Header wie bytesOut_Handler() im Live-Pfad.
#include <iostream>
#include <vector>
#include <mutex>
#include <fstream>
#include <iterator>
#include <cstdint>
#include <algorithm>

std::mutex data_mutex;
void ssrz_listener(std::vector<uint8_t>);

#include "../ssrzrcv.cpp"

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "usage: " << argv[0] << " <rtcm3-frames.bin>\n";
        return 1;
    }
    std::ifstream f(argv[1], std::ios::binary);
    if (!f) {
        std::cerr << "cannot open " << argv[1] << "\n";
        return 1;
    }
    /* Streaming: blockweise lesen, damit auch FIFO bzw. wachsende Dateien
       (z. B. von str2str aus einem NTRIP-Stream beschrieben) verarbeitet
       werden. Der Puffer behaelt unvollstaendige Frames bis zum naechsten
       Block. */
    const size_t CHUNK = 4096;
    std::vector<uint8_t> chunk_buf(CHUNK);
    std::vector<uint8_t> buf;
    size_t i = 0, frames = 0;
    const size_t limit = (size_t)(argc > 2 ? atoi(argv[2]) : 1000000);

    for (;;) {
        f.read((char *)chunk_buf.data(), (std::streamsize)CHUNK);
        std::streamsize n = f.gcount();
        if (n > 0) buf.insert(buf.end(), chunk_buf.begin(), chunk_buf.begin() + n);

        while (i + 6 <= buf.size()) {
            if (buf[i] != 0xD3) { i++; continue; }
            size_t len = (((size_t)buf[i + 1] & 0x03) << 8) | buf[i + 2];
            if (i + 3 + len + 3 > buf.size()) break;   /* Frame noch unvollstaendig */
            std::vector<uint8_t> chunk(8 + 3 + len + 3, 0);
            std::copy(buf.begin() + i, buf.begin() + i + 3 + len + 3, chunk.begin() + 8);
            ssrz_listener(chunk);
            frames++;
            i += 3 + len + 3;
            if (frames >= limit) break;
        }
        if (frames >= limit || n <= 0) break;          /* Limit bzw. EOF */

        if (i > 0) {                                   /* Puffer kompaktieren */
            buf.erase(buf.begin(), buf.begin() + (std::ptrdiff_t)i);
            i = 0;
        }
    }
    std::cerr << "[file] " << frames << " frames, " << buf.size() << " bytes\n";

    // Grid-Dump (ZM013 -> unique_coordinates): lat,lon in Grad, hgt
    std::cout << "# grid points: " << unique_coordinates.size() << "\n";
    for (const auto &c : unique_coordinates) {
        std::cout << "GRID," << c[0] * 180.0 / M_PI << ","
                  << c[1] * 180.0 / M_PI << "," << c[2] << "\n";
    }
    return 0;
}

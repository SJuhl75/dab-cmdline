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
#include <poll.h>
#include <fcntl.h>
#include <unistd.h>

std::mutex data_mutex;
void ssrz_listener(std::vector<uint8_t>);

#include "../ssrzrcv.cpp"

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "usage: " << argv[0] << " <ssrz-stream> [max-frames] [eph-stream]\n"
                     "  eph-stream (optional) liefert Broadcast-Ephemeriden (1019/1020/\n"
                     "  1042/1046) fuer die IODE; alternativ per SSRZ_EPH=<pfad>.\n";
        return 1;
    }
    const char *in_main = argv[1];
    const size_t limit = (size_t)(argc > 2 ? atoi(argv[2]) : 1000000);
    const char *in_eph  = (argc > 3) ? argv[3] : getenv("SSRZ_EPH");

    int fd_main = open(in_main, O_RDONLY);
    if (fd_main < 0) { std::cerr << "cannot open " << in_main << "\n"; return 1; }
    int fd_eph = in_eph ? open(in_eph, O_RDONLY) : -1;

    struct pollfd pfd[2];
    pfd[0].fd = fd_main; pfd[0].events = POLLIN; pfd[0].revents = 0;
    pfd[1].fd = fd_eph;  pfd[1].events = POLLIN; pfd[1].revents = 0;
    const int nfd = (fd_eph >= 0) ? 2 : 1;

    std::vector<uint8_t> buf[2];
    uint8_t chunk[4096];
    size_t frames = 0;

    /* RTCM-Frames eines Puffers abarbeiten (s=0: SSRZ-Stream, s=1: Eph). */
    auto extract = [&](int s) {
        size_t i = 0;
        while (i + 6 <= buf[s].size()) {
            if (buf[s][i] != 0xD3) { i++; continue; }
            size_t len = (((size_t)buf[s][i + 1] & 0x03) << 8) | buf[s][i + 2];
            if (i + 3 + len + 3 > buf[s].size()) break;       /* unvollstaendig */
            if (s == 0) {
                std::vector<uint8_t> f(8 + 3 + len + 3, 0);
                std::copy(buf[s].begin() + i, buf[s].begin() + i + 3 + len + 3,
                          f.begin() + 8);
                ssrz_listener(f);
                frames++;
            } else {
                track_rtcm_eph(buf[s].data() + i + 3, (int)len);
            }
            i += 3 + len + 3;
        }
        if (i > 0) buf[s].erase(buf[s].begin(), buf[s].begin() + (std::ptrdiff_t)i);
    };

    /* Eph-Quelle vorab einlesen: die IODE muss bekannt sein, bevor die ersten
       Orbit-Nachrichten erzeugt werden. Bei einer FIFO endet der Vorlauf nach
       2 s ohne neue Daten. */
    if (nfd > 1) {
        struct pollfd pe = pfd[1];
        while (pe.fd >= 0) {
            if (poll(&pe, 1, 2000) <= 0) break;
            ssize_t n = read(pe.fd, chunk, sizeof chunk);
            if (n <= 0) { close(pe.fd); pe.fd = -1; break; }
            buf[1].insert(buf[1].end(), chunk, chunk + n);
        }
        extract(1);
        pfd[1] = pe;
    }

    while (frames < limit && (pfd[0].fd >= 0 || (nfd > 1 && pfd[1].fd >= 0))) {
        if (poll(pfd, nfd, 1000) < 0) break;
        for (int s = nfd - 1; s >= 0; s--) {    /* Eph zuerst */
            if (pfd[s].fd < 0) continue;
            if (!(pfd[s].revents & (POLLIN | POLLHUP | POLLERR))) continue;
            ssize_t n = read(pfd[s].fd, chunk, sizeof chunk);
            if (n <= 0) {                       /* Quelle beendet */
                close(pfd[s].fd);
                pfd[s].fd = -1;
                continue;
            }
            buf[s].insert(buf[s].end(), chunk, chunk + n);
            extract(s);
        }
    }
    std::cerr << "[file] " << frames << " SSRZ-Frames, IODE-Quelle "
              << (in_eph ? in_eph : "-") << "\n";

    // Grid-Dump (ZM013 -> unique_coordinates): lat,lon in Grad, hgt
    std::cout << "# grid points: " << unique_coordinates.size() << "\n";
    for (const auto &c : unique_coordinates) {
        std::cout << "GRID," << c[0] * 180.0 / M_PI << ","
                  << c[1] * 180.0 / M_PI << "," << c[2] << "\n";
    }
    return 0;
}

// Synthetischer ZM006-Roundtrip: baut ZM012/ZMB006 + ZM006, laesst den
// Decoder laufen und erzeugt daraus eine RTCM-4076-Nachricht.
// Build (aus example-sj-1/):
//   g++ -std=c++11 -pthread -I. tools/zm006_test.cpp -o /tmp/zm006_test
#include <mutex>
#include <cstdio>
#include <cmath>
#include <vector>
#include <algorithm>

std::mutex data_mutex;
#include "../ssrzrcv.cpp"

/* SSRZ-Prefix-Code (wie fields()): n0 Startbits, db Inkrement, All-Einsen
   ist der Fortsetzungsmarker. */
static void put_pc(BitWriter& w, long value, int n0, int db)
{
    int delta = n0;
    long v = value;
    for (int guard = 0; guard < 64; guard++) {
        long cap = (1L << delta) - 1;
        if (v < cap) {
            w.put((uint32_t)v, delta);
            return;
        }
        w.put((uint32_t)cap, delta);
        v -= cap;
        delta += db;
        if (delta > 30) break;
    }
}

static void append_bits(BitWriter& dst, const BitWriter& src)
{
    for (size_t i = 0; i < src.nbits; i++) {
        int bit = (src.data[i / 8] >> (7 - (i % 8))) & 1;
        dst.put((uint32_t)bit, 1);
    }
}

static void send_content(BitWriter& w)
{
    std::vector<uint8_t> payload;
    payload.push_back(0xFF);
    payload.push_back(0xA7);
    payload.insert(payload.end(), w.data.begin(), w.data.end());
    std::vector<uint8_t> frame = build_rtcm_frame(payload);
    std::vector<uint8_t> buf(8 + frame.size(), 0);
    std::copy(frame.begin(), frame.end(), buf.begin() + 8);
    ssrz_listener(buf);
}

static void put_zdb062(BitWriter& w, double coeff, double res, int p)
{
    long long raw = (long long)std::llround(coeff / res);
    int sign = (raw < 0) ? -1 : 1;
    unsigned long long mag = (unsigned long long)(raw < 0 ? -raw : raw);
    unsigned long long q = mag >> p;
    unsigned long long r = mag & ((1ULL << p) - 1);
    for (unsigned long long i = 0; i < q; i++) w.put(1, 1);
    w.put(0, 1);                       // ZDF304 Endzeichen
    w.put(sign < 0 ? 1u : 0u, 1);      // ZDF303
    w.put((uint32_t)r, p);             // ZDF305
}

static void build_zm012()
{
    BitWriter w;
    put_pc(w, 11, 2, 1);               // ZDF002 = ZM012
    w.put(0, 2);                       // ZDF005 metadata IOD
    w.put(3, 8);                       // ZDF020 metadata tag 3
    w.put(6, 8);                       // ZDF003 block type ZMB006

    BitWriter b;
    b.put(1, 6);                       // ZDB018 ZDF053 UI = 1 s
    b.put(0, 6);                       // ZDB018 ZDF054 offset = 0
    b.put(4, 8);                       // ZDF110 model = 4
    b.put(0, 8);                       // ZDF111 version = 0
    b.put(4, 8);                       // ZDF112 n_int = 4
    b.put_s(9, 32);                    // N_vtec = 9
    b.put_s(1, 32);                    // layers = 1
    b.put_s(2, 32);                    // degree N = 2
    b.put_s(2, 32);                    // order M = 2
    b.put(2, 8);                       // ZDF113 n_flt = 2
    b.put(0, 32);                      // 0.0
    b.put(0x43E10000u, 32);            // 450.0 km
    put_pc(b, 1, 2, 1);                // ZDF129 encoder = Rice
    put_pc(b, 10, 8, 0);               // ZDF082 = 10 -> 0.0001 TECU

    w.put((uint32_t)b.nbits, 13);      // ZDF021 block length
    append_bits(w, b);
    w.put(0, 8);                       // ZDF020 = 0 (Ende)
    send_content(w);
}

static void build_zm006()
{
    static const double coeff[9] = {20.3666, 1.2345, -0.5, 0.25, 0.125,
                                    -0.0625, 0.03125, 0.75, -0.375};
    BitWriter w;
    put_pc(w, 5, 2, 1);                // ZDF002 = ZM006
    w.put(0, 10);                      // ZDF050 t15 = 0
    w.put(1, 1);                       // ZDF330 valid
    put_pc(w, 7, 3, 1);                // ZDF331 -> p = 17
    for (int i = 0; i < 9; i++) put_zdb062(w, coeff[i], 0.0001, 17);
    send_content(w);
}

int main()
{
    build_zm012();
    build_zm006();

    if (!g_vtec.valid || g_vtec.n_layers != 1 ||
        g_vtec.layer[0].n_deg != 2 || g_vtec.layer[0].m_ord != 2 ||
        (int)g_vtec.layer[0].cos_coeff.size() != 6 ||
        (int)g_vtec.layer[0].sin_coeff.size() != 3) {
        fprintf(stderr, "FAIL: ZM006 decode (valid=%d layers=%d N=%d M=%d cos=%zu sin=%zu)\n",
                (int)g_vtec.valid, g_vtec.n_layers, g_vtec.layer[0].n_deg,
                g_vtec.layer[0].m_ord, g_vtec.layer[0].cos_coeff.size(),
                g_vtec.layer[0].sin_coeff.size());
        return 1;
    }
    if (fabs(g_vtec.layer[0].cos_coeff[0] - 20.3666) > 1e-4) {
        fprintf(stderr, "FAIL: C00=%.6f\n", g_vtec.layer[0].cos_coeff[0]);
        return 1;
    }

    BitWriter e;
    if (!put_ssr_vtec(e)) {
        fprintf(stderr, "FAIL: put_ssr_vtec\n");
        return 1;
    }
    std::vector<uint8_t> frame = build_rtcm_frame(e.data);
    FILE* fp = fopen("/tmp/zm006_rtcm.bin", "wb");
    if (!fp) return 1;
    fwrite(frame.data(), 1, frame.size(), fp);
    fclose(fp);

    printf("OK: ZM006 decoded, 4076 frame written to /tmp/zm006_rtcm.bin (%zu bytes)\n",
           frame.size());
    return 0;
}

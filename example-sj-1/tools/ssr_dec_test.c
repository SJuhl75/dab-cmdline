/*------------------------------------------------------------------------------
 * ssr_dec_test.c : RTKLIB-Gegenprobe fuer die aus SSRZ erzeugten RTCM3-SSR-Frames
 *
 * Liest eine RTCM3-Datei (z.B. /tmp/ssr_rtcm.bin) mit den RTKLIB-eigenen
 * Decodern (input_rtcm3 -> decode_ssr1/2/3) und gibt je Nachricht Typ, TOW,
 * UDI, IOD, Anzahl aktualisierter Satelliten und die Korrekturwerte aus.
 * MT 4076 (VTEC-Kugelflaechenfunktionen) wird gegen /tmp/ssr_vtec.csv aus
 * dem ZM006-Decoder verglichen (Toleranz 0.003 TECU).
 *
 * Build (WICHTIG: ohne -DENAGLO/-DENAGAL/-DENACMP/-DENAQZS sind
 * NSATGLO/NSATGAL/NSATCMP = 0 und satno() liefert fuer diese Systeme 0):
 *   gcc -O1 -DENAGPS -DENAGLO -DENAGAL -DENAQZS -DENACMP -DNFREQ=3 \
 *       -I /opt/GitHub/RTKLIB/src tools/ssr_dec_test.c \
 *       /opt/GitHub/RTKLIB/src/rtcm.c /opt/GitHub/RTKLIB/src/rtcm2.c \
 *       /opt/GitHub/RTKLIB/src/rtcm3.c /opt/GitHub/RTKLIB/src/rtcm3e.c \
 *       /opt/GitHub/RTKLIB/src/rtkcmn.c /opt/GitHub/RTKLIB/src/trace.c \
 *       -lm -o /tmp/ssr_dec_test
 * Fuer RTKLIB-Trace nach /tmp/ssr_trace.txt zusaetzlich -DTRACE setzen.
 * Usage: /tmp/ssr_dec_test [datei]
 *-----------------------------------------------------------------------------*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "rtklib.h"

/* t0-Index der Korrekturart: 0=orbit, 1=clock, 4=code bias */
static int t0_idx(int type)
{
    switch (type) {
        case 1057: case 1063: case 1240: case 1252: case 1258: return 0;
        case 1058: case 1064: case 1241: case 1253: case 1259: return 1;
        case 1059: case 1065: case 1242: case 1254: case 1260: return 4;
        default: return -1;
    }
}
static const char *kind(int type)
{
    switch (t0_idx(type)) {
        case 0: return "orbit";
        case 1: return "clock";
        case 4: return "cbias";
        default: return "other";
    }
}
/* GNSS aus der Nachrichtennummer */
static int sys_of(int type)
{
    if (type >= 1057 && type <= 1062) return SYS_GPS;
    if (type >= 1063 && type <= 1068) return SYS_GLO;
    if (type >= 1240 && type <= 1245) return SYS_GAL;
    if (type >= 1246 && type <= 1251) return SYS_QZS;
    if (type >= 1252 && type <= 1257) return SYS_SBS;
    if (type >= 1258 && type <= 1263) return SYS_CMP;
    return 0;
}
/* in dieser Nachricht aktualisiert? (System muss passen, sonst zaehlt ein
   Satellit aus einer frueheren Nachricht derselben Epoche mit) */
static int upd(const rtcm_t *rtcm, int sat, int idx, int sys)
{
    const ssr_t *s = &rtcm->ssr[sat-1];
    int prn;
    if (!s->update) return 0;
    if (satsys(sat, &prn) != sys) return 0;
    if (s->t0[idx].time != rtcm->time.time) return 0;
    return fabs(s->t0[idx].sec - rtcm->time.sec) < 1E-6;
}

/* Erwartete ZM006-Koeffizienten aus /tmp/ssr_vtec.csv (Dump des Decoders). */
typedef struct {
    int  layer;
    char kind;      /* 'C' oder 'S' */
    int  idx;       /* 0-basiert je Layer und Art */
    double val;
} vtec_exp_t;

static int load_vtec_csv(const char *path, vtec_exp_t *e, int max)
{
    FILE *fp = fopen(path, "r");
    char line[256];
    int n = 0;
    if (!fp) return -1;
    if (!fgets(line, sizeof line, fp)) { fclose(fp); return -1; }
    while (n < max && fgets(line, sizeof line, fp)) {
        int epoch, t15, layer, idx;
        char kind;
        double v;
        if (sscanf(line, "%d,%d,%d,%c,%d,%lf", &epoch, &t15, &layer,
                   &kind, &idx, &v) == 6) {
            e[n].layer = layer;
            e[n].kind  = kind;
            e[n].idx   = idx;
            e[n].val   = v;
            n++;
        }
    }
    fclose(fp);
    return n;
}

/* 4076-Koeffizienten aus RTKLIB gegen den ZM006-Dump vergleichen. */
static void compare_vtec(const rtcm_t *rtcm)
{
    vtec_exp_t exp[1200];
    int ne = load_vtec_csv("/tmp/ssr_vtec.csv", exp, 1200);
    const ssr_ion_t *ion = &rtcm->ssr_ion;
    int ei = 0, cnt = 0, bad = 0;
    double maxd = 0.0;

    if (ne <= 0) {
        printf("VTEC check: no /tmp/ssr_vtec.csv reference, skipped\n");
        return;
    }
    for (int l = 0; l < ion->n_layers; l++) {
        const ionlayer_sphharm_t *ly = &ion->ionlayers_sph_harm[l];
        int ci = 0, si = 0;
        for (int m = 0; m <= ly->m_order; m++) {
            for (int n = m; n <= ly->n_degree; n++, ci++) {
                if (ei >= ne || exp[ei].layer != l || exp[ei].kind != 'C' ||
                    exp[ei].idx != ci) continue;
                double d = fabs(exp[ei].val - ly->cos_coeff[ci]);
                if (isnan(exp[ei].val) || isnan(ly->cos_coeff[ci])) d = 0.0;
                if (d > maxd) maxd = d;
                if (d > 0.003) bad++;
                cnt++;
                ei++;
            }
        }
        for (int m = 1; m <= ly->m_order; m++) {
            for (int n = m; n <= ly->n_degree; n++, si++) {
                if (ei >= ne || exp[ei].layer != l || exp[ei].kind != 'S' ||
                    exp[ei].idx != si) continue;
                double d = fabs(exp[ei].val - ly->sin_coeff[si]);
                if (isnan(exp[ei].val) || isnan(ly->sin_coeff[si])) d = 0.0;
                if (d > maxd) maxd = d;
                if (d > 0.003) bad++;
                cnt++;
                ei++;
            }
        }
    }
    if (ei != ne) bad++;
    printf("VTEC check: %d/%d coefficients compared, max|diff|=%.6f TECU -> %s\n",
           cnt, ne, maxd, (bad == 0) ? "PASS" : "FAIL");
}

int main(int argc, char **argv)
{
    const char *file = (argc > 1) ? argv[1] : "/tmp/ssr_rtcm.bin";
    FILE *fp = fopen(file, "rb");
    rtcm_t *rtcm;
    char id[16];
    int ret, type, idx, week, nframe = 0, nsat, sat, k, first, sys;
    int saw_vtec = 0;

    if (!fp) { fprintf(stderr, "cannot open %s\n", file); return 1; }
    rtcm = (rtcm_t *)calloc(1, sizeof(rtcm_t));
    if (!rtcm) { fprintf(stderr, "alloc failed\n"); return 1; }
    if (!init_rtcm(rtcm)) { fprintf(stderr, "init_rtcm failed\n"); return 1; }
    traceopen("/tmp/ssr_trace.txt");
    tracelevel(4);

    while ((ret = input_rtcm3f(rtcm, fp)) != -2) {
        if (ret <= 0) continue;              /* 0: 4k-Block, 2: nicht unterstuetzt */
        type = (int)getbitu(rtcm->buff, 24, 12);   /* MT aus dem Frame-Header */
        sys  = sys_of(type);
        idx  = t0_idx(type);
        if (type == 4076) {
            const ssr_ion_t *ion = &rtcm->ssr_ion;
            printf("[%2d] MT 4076 vtec layers=%d ref=%d udi=%d :",
                   ++nframe, ion->n_layers, ion->ref_epoch_s,
                   ion->update_interval_s);
            for (k = 0; k < ion->n_layers; k++) {
                const ionlayer_sphharm_t *ly = &ion->ionlayers_sph_harm[k];
                printf(" L%d h=%.0fkm N=%d M=%d C00=%.4f", k,
                       ly->height_km, ly->n_degree, ly->m_order,
                       ly->cos_coeff[0]);
            }
            printf("\n");
            saw_vtec = 1;
            continue;
        }
        if (idx < 0) {
            printf("[%2d] MT %4d %-5s (nicht SSR)\n", ++nframe, type, kind(type));
            continue;
        }
        nsat = 0;
        for (sat = 1; sat <= MAXSAT; sat++) if (upd(rtcm, sat, idx, sys)) nsat++;

        /* UDI/IOD am ersten tatsaechlich aktualisierten Satelliten ablesen */
        {
            int fs = 1;
            for (sat = 1; sat <= MAXSAT; sat++) if (upd(rtcm, sat, idx, sys)) { fs = sat; break; }
            printf("[%2d] MT %4d %-5s tow=%9.1f udi=%5.1f iod=%3d nsat=%2d :",
                   ++nframe, type, kind(type), time2gpst(rtcm->time, &week),
                   rtcm->ssr[fs-1].udi[idx], rtcm->ssr[fs-1].iod[idx], nsat);
        }

        first = 1;
        for (sat = 1; sat <= MAXSAT && nsat > 0; sat++) {
            if (!upd(rtcm, sat, idx, sys)) continue;
            satno2id(sat, id);
            if (idx == 0) {
                printf("%s%s:%.4f/%.4f/%.4f", first?"":" ", id,
                       rtcm->ssr[sat-1].deph[0], rtcm->ssr[sat-1].deph[1],
                       rtcm->ssr[sat-1].deph[2]);
            } else if (idx == 1) {
                printf("%s%s:%.4f", first?"":" ", id, rtcm->ssr[sat-1].dclk[0]);
            } else {
                for (k = 0; k < MAXCODE; k++) {
                    if (rtcm->ssr[sat-1].cbias[k] == 0.0f) continue;
                    printf("%s%s[%s]:%.2f", first?"":" ", id,
                           code2obs((uint8_t)(k+1)),
                           (double)rtcm->ssr[sat-1].cbias[k]);
                    first = 0;
                }
            }
            first = 0;
        }
        printf("\n");
    }
    if (saw_vtec) compare_vtec(rtcm);
    printf("--- %d Nachrichten gelesen, nmsg3-Gesamtzaehler: %d\n",
           nframe, rtcm->nmsg3[0]);
    free_rtcm(rtcm);
    free(rtcm);
    fclose(fp);
    traceclose();
    return 0;
}

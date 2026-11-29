#!/usr/bin/env python3
"""compare_pos.py - RTKLIB-Loesungen (.pos) gegen eine Soll-Koordinate pruefen

Aufruf:
    compare_pos.py <lat> <lon> <h> <name>=<datei> [<name>=<datei> ...]
Beispiel:
    compare_pos.py 49.058946982 8.791170790 246.8942 \
        single=/tmp/pos_A.out ppp=/tmp/pos_B.out ppp_ssr=/tmp/pos_C.out

Ausgegeben wird je Loesung:
  - Anzahl Epochen, Zeitraum, mittlere Satellitenzahl, Q-Verteilung
  - Mittelwert und Streuung (Std) der Abweichung in Ost/Nord/Hoehe
  - RMS der Abweichung (Genauigkeit gegen die Soll-Koordinate)
  - RMS um den eigenen Mittelwert (Praezision, ohne Soll-Koordinate)
  - Konvergenz: erste Epoche, ab der |dOst|,|dNord| < 1 m bleiben
  - mittlere Standardabweichungen aus der .pos (sdx/sdy/sdz)

Die Hoehe ist getrennt ausgewiesen: bei geaenderter Antennenmontage ist sie
nicht mit der Soll-Koordinate vergleichbar, die Horizontalen schon.
"""
import sys
import math

WGS84_A = 6378137.0
WGS84_F = 1.0 / 298.257223563
E2 = WGS84_F * (2.0 - WGS84_F)


def llh2ecef(lat, lon, h):
    la, lo = math.radians(lat), math.radians(lon)
    n = WGS84_A / math.sqrt(1.0 - E2 * math.sin(la) ** 2)
    return ((n + h) * math.cos(la) * math.cos(lo),
            (n + h) * math.cos(la) * math.sin(lo),
            (n * (1.0 - E2) + h) * math.sin(la))


def ecef2enu(dx, dy, dz, lat, lon):
    la, lo = math.radians(lat), math.radians(lon)
    e = -math.sin(lo) * dx + math.cos(lo) * dy
    n = (-math.sin(la) * math.cos(lo) * dx
         - math.sin(la) * math.sin(lo) * dy
         + math.cos(la) * dz)
    u = (math.cos(la) * math.cos(lo) * dx
         + math.cos(la) * math.sin(lo) * dy
         + math.sin(la) * dz)
    return e, n, u


def read_pos(path):
    rows = []
    try:
        fh = open(path, errors="replace")
    except OSError:
        return rows
    for line in fh:
        if line.startswith("%") or ";" not in line:
            continue
        f = [x.strip() for x in line.split(";")]
        if len(f) < 9:
            continue
        try:
            x, y, z = float(f[1]), float(f[2]), float(f[3])
            q, ns = int(f[4]), int(f[5])
            sd = (float(f[6]), float(f[7]), float(f[8]))
        except ValueError:
            continue
        if q == 0:
            continue
        rows.append((f[0], x, y, z, q, ns, sd))
    return rows


def rms(v):
    return math.sqrt(sum(x * x for x in v) / len(v)) if v else 0.0


def std(v):
    if len(v) < 2:
        return 0.0
    m = sum(v) / len(v)
    return math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1))


def mean(v):
    return sum(v) / len(v) if v else 0.0


def evaluate(name, path, ref):
    rows = read_pos(path)
    if not rows:
        print("%-10s  keine Loesung (Datei fehlt oder Q=0)" % name)
        return
    e0, n0, u0 = ref
    de, dn, du = [], [], []
    for _, x, y, z, _, _, _ in rows:
        a, b, c = ecef2enu(x - e0, y - n0, z - u0, REF_LAT, REF_LON)
        de.append(a)
        dn.append(b)
        du.append(c)
    qs = {}
    for r in rows:
        qs[r[4]] = qs.get(r[4], 0) + 1
    qtxt = " ".join("Q%d=%d" % (k, v) for k, v in sorted(qs.items()))
    nss = mean([r[5] for r in rows])
    sx = mean([r[6][0] for r in rows])
    sy = mean([r[6][1] for r in rows])
    sz = mean([r[6][2] for r in rows])

    def around(v):
        m = mean(v)
        return rms([x - m for x in v])

    conv = None
    for i in range(len(de)):
        rest_e, rest_n = de[i:], dn[i:]
        # mindestens 30 Epochen Rest, damit "konvergiert" belastbar ist
        if len(rest_e) >= 30 and all(abs(a) < 1.0 and abs(b) < 1.0
                                     for a, b in zip(rest_e, rest_n)):
            conv = rows[i][0]
            break

    print("%-10s  n=%4d  %s .. %s" % (name, len(rows), rows[0][0][11:19],
                                      rows[-1][0][11:19]))
    print("           %s  ns=%.1f  sigma=(%.2f %.2f %.2f) m"
          % (qtxt, nss, sx, sy, sz))
    print("           Abw. Soll   O:%+7.3f N:%+7.3f H:%+7.3f m   RMS2D=%6.3f m"
          % (mean(de), mean(dn), mean(du), rms([math.hypot(a, b)
                                                for a, b in zip(de, dn)])))
    print("           Streuung    O:%7.3f N:%7.3f H:%7.3f m   (1-sigma um"
          " eigenen Mittelwert)" % (std(de), std(dn), std(du)))
    print("           Praezision  O:%7.3f N:%7.3f H:%7.3f m   (RMS um eigenen"
          " Mittelwert)" % (around(de), around(dn), around(du)))
    print("           Konvergenz <1 m 2D: %s" % (conv if conv else "nicht erreicht"))


if __name__ == "__main__":
    if len(sys.argv) < 5:
        print(__doc__)
        sys.exit(1)
    REF_LAT = float(sys.argv[1])
    REF_LON = float(sys.argv[2])
    REF_H = float(sys.argv[3])
    ref = llh2ecef(REF_LAT, REF_LON, REF_H)
    print("Soll: %.9f N  %.9f E  %.4f m" % (REF_LAT, REF_LON, REF_H))
    print()
    for arg in sys.argv[4:]:
        if "=" not in arg:
            continue
        name, path = arg.split("=", 1)
        evaluate(name, path, ref)

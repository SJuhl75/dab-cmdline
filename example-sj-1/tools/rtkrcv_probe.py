#!/usr/bin/env python3
"""rtkrcv-Probe: Status von der Telnet-Konsole und N Sekunden sol1-Stream.

Aufruf:  rtkrcv_probe.py [console-port] [sol-port] [sekunden]
Default: 5021 5005 5
"""
import socket
import sys
import time

HOST = "127.0.0.1"
console = int(sys.argv[1]) if len(sys.argv) > 1 else 5021
solport = int(sys.argv[2]) if len(sys.argv) > 2 else 5005
secs = float(sys.argv[3]) if len(sys.argv) > 3 else 5.0

try:
    s = socket.create_connection((HOST, console), 3)
    time.sleep(0.3)
    s.sendall(b"status 1\r\n")
    time.sleep(0.6)
    s.settimeout(1.0)
    try:
        while True:
            d = s.recv(4096)
            if not d:
                break
            sys.stdout.write(d.decode("utf-8", "replace"))
    except socket.timeout:
        pass
    s.close()
except Exception as e:
    print(f"console {console}: {e}", file=sys.stderr)

print(f"--- sol1 ({solport}), {secs:g}s ---", flush=True)
try:
    c = socket.create_connection((HOST, solport), 3)
    c.settimeout(secs)
    t0 = time.time()
    while time.time() - t0 < secs:
        d = c.recv(4096)
        if not d:
            break
        sys.stdout.write(d.decode("utf-8", "replace"))
    c.close()
except Exception as e:
    print(f"sol1: {e}", file=sys.stderr)

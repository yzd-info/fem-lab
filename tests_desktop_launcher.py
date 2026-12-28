#!/usr/bin/env python3
"""Smoke test for an ephemeral loopback port used by the desktop launcher."""
from pathlib import Path
import subprocess
import sys
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent

# Neden: app'in görünmeyen sunucu başlangıcını aynı CLI ile sınamak, sabit port ve elle açılan tarayıcı bağımlılığını önler.
def main():
    process = subprocess.Popen([sys.executable, 'server.py', '--port', '0'], cwd=ROOT,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    try:
        line = process.stdout.readline().strip()
        if not line.startswith('FEMLAB_PORT='):
            raise SystemExit(f'FAIL server did not announce an ephemeral port: {line!r}')
        port = int(line.split('=', 1)[1])
        if not 1 <= port <= 65535:
            raise SystemExit(f'FAIL invalid selected port: {port}')
        with urlopen(f'http://127.0.0.1:{port}/heat2d.html', timeout=3) as response:
            page = response.read().decode('utf-8')
            if response.status != 200 or '2D HEAT CONDUCTION' not in page:
                raise SystemExit('FAIL the desktop server did not serve the 2D page')
        print(f'OK   server selects an ephemeral loopback port and serves 2D FEM LAB ({port})')
    finally:
        process.terminate()
        try:
            process.wait(timeout=3)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait(timeout=3)


if __name__ == '__main__':
    main()

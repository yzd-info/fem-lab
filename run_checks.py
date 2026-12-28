#!/usr/bin/env python3
"""run_checks.py — yerel geliştirme otomasyonu: bütün kontrolleri tek komutla, aynı sırayla çalıştırır.

    python3 run_checks.py              hepsi (CI'daki test komutlarının tamamı + statik denetimler)
    python3 run_checks.py --transient  yalnız zamana bağlı modül + statik denetimler
    python3 run_checks.py --heat2d     yalnız 2B ısı modülü
    python3 run_checks.py --desktop    masaüstü başlatıcı ↔ geçici yerel sunucu
    python3 run_checks.py --quick      uzun doğrulamaları (girdi korpusu, --full doğrulama) atlar; ATLADIĞINI yazar
    python3 run_checks.py --only ad    adı "ad" içeren adımlar

Yeni bir test altyapısı DEĞİLDİR: var olan test dosyalarını çağırır. Bir adım sıfırdan farklı çıkış koduyla biterse,
zaman aşımına uğrarsa ya da çıktısında FAIL satırı varsa başarısızdır; son satırdaki özet ve çıkış kodu bunu taşır.
Ek olarak: JavaScript ve Python sözdizimi; CI iş akışındaki test komutlarıyla bu listenin AYNI olması (biri eklenip öteki
unutulmasın); sayfanın yerel betiklerinin sunucunun beyaz listesinde olması; koşudan sonra çalışma ağacında yeni dosya
oluşmadığı. Her adımın tam çıktısı geçici bir klasöre yazılır.
Gerçek tarayıcıda yerleşim ve çizim (SVG, 3B) burada ÇALIŞTIRILMAZ. tests_transient_setup.js, transient_ui.js'i sahte bir
sayfada yalnız kurulum → çözücü bağlantısı için çalıştırır; transient3d.js ve fem_sim3d.js için yalnız sözdizimi denetlenir.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PY, NODE = sys.executable, shutil.which('node')
ES_MODULES = ('transient3d.js', 'fem_sim3d.js')

# (grup, uzun mu, komut) — komut CI iş akışındaki yazımla aynıdır (python/node yerine bu makinedeki yorumlayıcı konur).
STEPS = [
    ('static', False, 'python tests.py'),
    ('static', False, 'node tests.js'),
    ('static', False, 'node tests_basis.js'),
    ('static', False, 'node tests_sim.js'),
    ('static', True, 'python verification/run_verification.py --full'),
    ('static', True, 'python verification/run_corpus.py'),
    ('transient', False, 'node tests_transient.js'),
    ('transient', False, 'python tests_transient.py'),
    ('transient', False, 'node tests_transient_physics.js'),
    ('transient', False, 'node tests_transient_ui.js'),
    ('transient', False, 'node tests_transient_setup.js'),
    ('transient', False, 'python verification/transient_skfem.py'),
    ('transient', False, 'python verification/transient_physics_skfem.py'),
    ('transient', False, 'node tests_transient_error.js'),
    ('transient', False, 'node tests_transient_teaching.js'),
    ('transient', False, 'python tests_transient_sheet.py'),
    ('transient', False, 'python tests_transient_sheet_campaign.py'),
    ('heat2d', False, 'node tests_heat2d.js'),
    ('heat2d', False, 'python verification/heat2d_skfem.py'),
    ('desktop', False, 'python tests_desktop_launcher.py'),
]


def syntax_checks():
    problems = []
    for path in sorted(ROOT.glob('*.js')):
        if path.name in ES_MODULES:
            run = subprocess.run([NODE, '--input-type=module', '--check'], input=path.read_text(encoding='utf-8'), capture_output=True, text=True)
        else:
            run = subprocess.run([NODE, '--check', str(path)], capture_output=True, text=True)
        if run.returncode:
            problems.append(f'{path.name}: {run.stderr.strip().splitlines()[-1]}')
    for path in sorted([*ROOT.glob('*.py'), *ROOT.glob('verification/*.py')]):
        try:
            compile(path.read_text(encoding='utf-8'), str(path), 'exec')
        except SyntaxError as error:
            problems.append(f'{path.name}: {error}')
    return problems


def ci_parity():
    """İş akışındaki test komutları ile STEPS aynı küme olmalı."""
    workflow = (ROOT / '.github' / 'workflows' / 'ci.yml').read_text(encoding='utf-8')
    in_ci = {m.strip() for m in re.findall(r'^\s*(?:- )?run: ((?:python|node) (?:tests|verification/)\S*(?: --\S+)?)\s*$', workflow, re.M)}
    here = {command for _, _, command in STEPS}
    return [f'only in ci.yml: {c}' for c in sorted(in_ci - here)] + [f'missing from ci.yml: {c}' for c in sorted(here - in_ci)]


def page_assets():
    """Sayfaların <script src> ile istediği her yerel dosya var olmalı ve server.py onu sunmalı."""
    served = (ROOT / 'server.py').read_text(encoding='utf-8')
    problems = []
    for page in ('index.html', 'transient.html', 'heat2d.html'):
        for name in re.findall(r'<script src="([^":]+\.js)"></script>', (ROOT / page).read_text(encoding='utf-8')):
            if not (ROOT / name).is_file():
                problems.append(f'{page}: {name} does not exist')
            if f"'/{name}'" not in served:
                problems.append(f'{page}: {name} is not in the server whitelist')
    return problems


def tree_state():
    run = subprocess.run(['git', 'status', '--porcelain', '--untracked-files=all'], cwd=ROOT, capture_output=True, text=True)
    return set(run.stdout.splitlines()) if run.returncode == 0 else None


def main():
    parser = argparse.ArgumentParser(description='Run all local checks of FEM LAB.')
    parser.add_argument('--transient', action='store_true', help='only the time dependent module')
    parser.add_argument('--heat2d', action='store_true', help='only the 2D heat module')
    parser.add_argument('--desktop', action='store_true', help='only desktop-launch integration')
    parser.add_argument('--quick', action='store_true', help='skip the long static verification steps')
    parser.add_argument('--only', help='run only the steps whose command contains this text')
    parser.add_argument('--timeout', type=int, default=900, help='seconds per step')
    options = parser.parse_args()
    if not NODE:
        print('node was not found: the JavaScript checks cannot run.')
        return 2
    logs = Path(tempfile.mkdtemp(prefix='femlab-checks-'))
    before = tree_state()
    results = []

    def record(name, ok, detail, seconds):
        results.append((name, ok, detail))
        print(f"{'PASS' if ok else 'FAIL'}  {name:55s} {detail}  ({seconds:.1f} s)", flush=True)

    for name, check in (('syntax: JavaScript and Python', syntax_checks), ('CI workflow ↔ this step list', ci_parity), ('page scripts ↔ server whitelist', page_assets)):
        start = time.time()
        problems = check()
        record(name, not problems, '; '.join(problems), time.time() - start)
    if not shutil.which('pdflatex'):
        print('NOTE  pdflatex not found: the LaTeX compilation checks inside tests.py, tests_transient_sheet.py and tests_transient_sheet_campaign.py will be skipped.')

    skipped = []
    for group, long, command in STEPS:
        if (options.transient and group != 'transient') or (options.heat2d and group != 'heat2d') or (options.desktop and group != 'desktop') or (options.only and options.only not in command):
            skipped.append(command)
            continue
        if options.quick and long:
            skipped.append(command)
            continue
        tool, *arguments = command.split()
        argv = [PY if tool == 'python' else NODE, *arguments]
        start = time.time()
        try:
            # PYTHON: Python'u kendisi çağıran JavaScript testi de aynı yorumlayıcıyı kullansın.
            run = subprocess.run(argv, cwd=ROOT, capture_output=True, text=True, timeout=options.timeout, env={**os.environ, 'PYTHON': PY})
            output, code = run.stdout + run.stderr, run.returncode
        except subprocess.TimeoutExpired:
            output, code = f'timeout after {options.timeout} s', -1
        log = logs / (re.sub(r'\W+', '_', command) + '.log')
        log.write_text(output, encoding='utf-8')
        passed, failed = len(re.findall(r'^OK\b', output, re.M)), len(re.findall(r'^FAIL\b', output, re.M))
        ok = code == 0 and failed == 0
        detail = f'{passed} OK, {failed} FAIL' if passed or failed else f'exit code {code}'
        record(command, ok, detail, time.time() - start)
        if not ok:
            lines = [line for line in output.splitlines() if line.startswith('FAIL')] or output.splitlines()[-15:]
            print('      ' + '\n      '.join(lines[:15]) + f'\n      full output: {log}')

    after = tree_state()
    if before is not None:
        created = sorted(after - before)
        record('working tree unchanged by the checks', not created, '; '.join(created[:8]), 0)

    failed = [name for name, ok, _ in results if not ok]
    print(f'\n{len(results) - len(failed)} of {len(results)} checks passed.  Logs: {logs}')
    if skipped:
        print(f'NOT RUN ({len(skipped)}): ' + '; '.join(skipped))
    if failed:
        print('FAILED: ' + '; '.join(failed))
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())

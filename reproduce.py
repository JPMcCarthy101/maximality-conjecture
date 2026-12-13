#!/usr/bin/env python3
"""Check this distribution, run Appendix B, and rebuild the manuscript in isolation."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
STEM = 'On_a_virtual_object_that_does_not_exist_v4'
PAPER = ROOT / 'paper' / STEM
CALC = ROOT / 'computations'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_files():
    records = (ROOT / 'SHA256SUMS').read_text(encoding='ascii').splitlines()
    for line in records:
        checksum, name = line.split('  ', 1)
        path = (ROOT / name).resolve()
        if not path.is_relative_to(ROOT) or not path.is_file() or digest(path) != checksum:
            raise SystemExit(f'File missing or changed: {name}')
    print(f'Checked {len(records)} file hashes.', flush=True)


def check_computations():
    run = subprocess.run([sys.executable, str(CALC / f'{STEM}_Checks.py'), '--audit-model'],
                         cwd=CALC, stdout=subprocess.PIPE, text=True, check=True)
    print(run.stdout, end='', flush=True)
    record = (CALC / 'checks-output.txt').read_text(encoding='utf-8')
    # The first line contains the versions of Python and SymPy.
    if run.stdout.splitlines()[1:] != record.splitlines()[1:]:
        raise SystemExit('The program completed but the results differ from checks-output.txt.')
    print('The results match the reference run.', flush=True)


def build(strict):
    env = dict(os.environ, SOURCE_DATE_EPOCH='1797120000', FORCE_SOURCE_DATE='1', TZ='UTC')
    if not shutil.which('pdflatex'):
        raise SystemExit('Install pdfLaTeX and add it to PATH to rebuild the paper.')
    with tempfile.TemporaryDirectory() as temp:
        target = Path(temp)
        tex = PAPER.with_suffix('.tex')
        shutil.copyfile(tex, target / tex.name)
        for _ in range(3):
            run = subprocess.run(['pdflatex', '-halt-on-error', '-file-line-error',
                                  '-interaction=nonstopmode', tex.name],
                                 cwd=target, env=env, stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT)
            if run.returncode:
                raise SystemExit(run.stdout.decode(errors='replace')[-2500:])
        log = (target / f'{STEM}.log').read_text(encoding='utf-8', errors='replace')
        if any(s in log for s in ('undefined references', 'undefined citations',
                                  'Label(s) may have changed', 'multiply defined')):
            raise SystemExit('Check cross-references in the LaTeX build.')
        result = digest(target / f'{STEM}.pdf')
        print('Rebuilt PDF SHA-256:', result)
        if result == digest(PAPER.with_suffix('.pdf')):
            print('Rebuilt PDF matches the supplied PDF byte for byte.')
        else:
            message = 'PDF built successfully but differs in bytes. Check TeX and font versions.'
            if strict:
                raise SystemExit(message)
            print(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument('--hashes-only', action='store_true', help='Check files without SymPy or TeX.')
    options.add_argument('--strict-pdf', action='store_true', help='Require identical PDF bytes.')
    args = parser.parse_args()
    check_files()
    if not args.hashes_only:
        check_computations()
        build(args.strict_pdf)


if __name__ == '__main__':
    main()

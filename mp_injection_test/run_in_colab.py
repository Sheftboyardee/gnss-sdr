# =====================================================================
# Fixed-input unit test for the correlator-level multipath injector.
#
# NEEDS NOTHING FROM THE SWEEP. No gnss-sdr binary, no GNU Radio, no
# Boost/VOLK/armadillo, no TEXBAT recording, no Drive mount, no GPU. It
# compiles four source files against each other and runs the result:
#
#   test_mp_injection.cc   the tests
#   mp_injection.h         weights, template, LS fit, combination
#   mp_channel.h           saved channel adapter
#   MATH_CONSTANTS.h       TWO_PI, which is 2*3.1415926535898, NOT 2*M_PI
#
# Both #includes are quoted, so a flat directory with all four files and
# -I. resolves them. Runs in ~2 s on a stock CPU runtime.
#
# Paste into any Colab notebook. MODE picks how the sources get here.
# =====================================================================

MODE = 'upload'   # 'upload' | 'clone' | 'drive'

import os
import subprocess
import sys

WORK = '/content/mptest'
NEEDED = ['test_mp_injection.cc', 'mp_injection.h', 'mp_channel.h', 'MATH_CONSTANTS.h']
os.makedirs(WORK, exist_ok=True)


def _flatten(src_paths):
    """Copy the four sources into WORK, flat. Quoted includes + -I. then work."""
    import shutil
    for p in src_paths:
        shutil.copy(p, os.path.join(WORK, os.path.basename(p)))


if MODE == 'upload':
    # Local edits do not need to be pushed. Select all four files at once in
    # the picker; re-running this cell after an edit re-uploads just that file.
    from google.colab import files
    print('Select: %s' % ', '.join(NEEDED))
    for name, blob in files.upload().items():
        with open(os.path.join(WORK, os.path.basename(name)), 'wb') as fh:
            fh.write(blob)

elif MODE == 'clone':
    # Requires the local changes to be PUSHED first, or you will silently test
    # an older revision -- the failure mode this whole exercise exists to avoid.
    REPO = 'https://github.com/Sheftboyardee/gnss-sdr.git'
    if not os.path.isdir('/content/gnss-sdr'):
        subprocess.run(['git', 'clone', '--depth', '1', REPO, '/content/gnss-sdr'],
                       check=True)
    head = subprocess.run(['git', '-C', '/content/gnss-sdr', 'log', '-1',
                           '--format=%h %ad %s', '--date=short'],
                          capture_output=True, text=True).stdout.strip()
    print('cloned HEAD: %s' % head)
    _flatten([
        '/content/gnss-sdr/mp_injection_test/test_mp_injection.cc',
        '/content/gnss-sdr/src/algorithms/tracking/libs/mp_injection.h',
        '/content/gnss-sdr/src/algorithms/tracking/libs/mp_channel.h',
        '/content/gnss-sdr/src/core/system_parameters/MATH_CONSTANTS.h',
    ])

elif MODE == 'drive':
    # If you keep a copy of the four files in MyDrive/TEXBAT/mp_test/.
    from google.colab import drive
    drive.mount('/content/drive', force_remount=False)
    d = '/content/drive/MyDrive/TEXBAT/mp_test'
    _flatten([os.path.join(d, n) for n in NEEDED])

else:
    raise SystemExit('MODE must be upload, clone or drive')

missing = [n for n in NEEDED if not os.path.exists(os.path.join(WORK, n))]
if missing:
    raise SystemExit('missing in %s: %s' % (WORK, ', '.join(missing)))
print('sources ready in %s\n' % WORK)


def build_and_run(out, extra, label):
    """Compile and run once; return True on a clean pass."""
    cmd = ['g++', '-std=c++17', '-I.', '-Wall', '-Wextra',
           'test_mp_injection.cc', '-o', out] + extra
    print('=' * 70)
    print('%s\n  %s' % (label, ' '.join(cmd)))
    print('=' * 70)
    c = subprocess.run(cmd, cwd=WORK, capture_output=True, text=True)
    if c.stderr.strip():
        print('--- compiler diagnostics ---')
        print(c.stderr.strip())
    if c.returncode != 0:
        print('\nCOMPILE FAILED (%d)' % c.returncode)
        return False
    r = subprocess.run([out], cwd=WORK, capture_output=True, text=True)
    print(r.stdout, end='')
    if r.stderr.strip():
        print('--- runtime diagnostics ---')
        print(r.stderr.strip())
    print('\nexit status: %d' % r.returncode)
    return r.returncode == 0


# Pass 1: optimised, the configuration the receiver actually ships.
ok_opt = build_and_run('/tmp/test_mp_O2', ['-O2'], 'PASS 1/2  -O2')

# Pass 2: address + UB sanitizers. combine() indexes
# corr_outs[n_base + j*n_base + i] by hand, so an off-by-one in the ray/tap
# arithmetic is an out-of-bounds read that -O2 will happily not notice --
# it would return plausible garbage and the value checks could still pass.
# This is the pass that makes test 7's indexing checks trustworthy.
print('\n')
ok_san = build_and_run('/tmp/test_mp_san',
                       ['-O1', '-g', '-fsanitize=address,undefined',
                        '-fno-sanitize-recover=all',
                        '-fno-omit-frame-pointer'],
                       'PASS 2/2  -fsanitize=address,undefined')

print('\n' + '=' * 70)
if ok_opt and ok_san:
    print('BOTH PASSES CLEAN.')
    print('mp_phase_rad acts as a phase on the complex ray amplitude, the')
    print('quadrature component survives the combine multiply, each ray and')
    print('tap is selected correctly, and the Doppler term rotates as 2*pi*fd*t.')
    print('')
    print('Template LS, channel validation, and clean C/A reference tests passed.')
    print('Full receiver and recorded-data validation remain separate.')
else:
    print('FAILURE: -O2 %s, sanitizers %s'
          % ('ok' if ok_opt else 'FAILED', 'ok' if ok_san else 'FAILED'))
    print('A sanitizer-only failure means the arithmetic is right but the')
    print('indexing reads out of bounds -- look at combine().')
print('=' * 70)

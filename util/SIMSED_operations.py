#!/usr/bin/env python
#
# Created Dec 2026 by R.Kessler (with Claude)
#
# Operations on SIMSED (or NON1ASED) models in one script. Replaces
#   SIMSED_check.exe, SIMSED_rebin.exe, SIMSED_extractSpec.exe (C programs)
#   and simsed_modify.py.
#
# Exactly one operation is required:
#
#  --check    diagnostic warnings on the SED time series (box-filter light
#             curves: late-time flux too high, large 2nd derivative).
#  --modify   write a modified copy of a model: cut DAY/LAM windows,
#             rebin DAY/LAM (discard bins), extrapolate early times.
#  --extract  extract one (interpolated) spectrum from a SIMSED model for
#             given SED parameters and epoch(s).
#
# Examples:
#   SIMSED_operations.py --check --path_model SIMSED.KNovae_BarnesKasen2013
#   SIMSED_operations.py --check --path_model $MYMODELS/SIMSED.XYZ --lamrange 1000 11000
#
#   SIMSED_operations.py --modify --path_model SIMSED.XYZ --rebin_day 2 --output out1
#   SIMSED_operations.py --modify --path_model SIMSED.XYZ \
#        --rebin_day 2 40 100 --rebin_day 5 100 400 --rebin_lam 2 --cutwin_lam 2000 12000 --output out2
#   SIMSED_operations.py --modify --path_model SIMSED.XYZ --cutwin_day 4 50 --cutwin_lam 1250 25000 --output out3
#   SIMSED_operations.py --modify --path_model SIMSED.XYZ --early_extrap 0.01 --output out4
#
#   SIMSED_operations.py --extract --path_model SIMSED.XYZ --trest 0 --par beta_max=0.15 m_solar=0.03 \
#                        KN_INDEX=-999 logm=-999 --output spec_dir
#   SIMSED_operations.py --extract --path_model SIMSED.XYZ --tlist epochs.txt --plist 0.15 0.03 \
#                        --z 0.05 --snr 20 100 --seed 123 --format snana --T0 58000 --output spec_dir
#
# SAFETY (hard rules, enforced in check_write_path()):
#   1. nothing is ever written under $SNDATA_ROOT (public area), except under
#      $SNDATA_ROOT/SIM (open to everyone, excluded from the public release);
#   2. input files are never overwritten: nothing is written inside the input
#      model directory and the script never deletes anything.
#
# =========================================================================

import os, sys, argparse, gzip, math, time, glob, shutil
import numpy as np

MODEL_CLASS_SIMSED   = "SIMSED"
MODEL_CLASS_NON1ASED = "NON1ASED"

SEDKEY_DICT = {
    MODEL_CLASS_SIMSED:   [ "SED:" ],
    MODEL_CLASS_NON1ASED: [ "NON1A:", "NONIA:" ]
}
IWD_DICT = {              # position of SED file name in the info-file line
    MODEL_CLASS_SIMSED:   1,
    MODEL_CLASS_NON1ASED: 3
}
INFO_FILE_DICT = {
    MODEL_CLASS_SIMSED:   "SED.INFO",
    MODEL_CLASS_NON1ASED: "NON1A.LIST"
}

FLAG_MODIFY = +1
FLAG_COPY   =  0
FLAG_REMOVE = -1

NXSNR        = 9                 # number of SNR inputs in tlist (2000-10000 A)
SNRLAM       = np.arange(2000.0, 2000.0 + 1000.0*NXSNR, 1000.0)
ZFLUXVAL     = 1.0E-20
MXREBIN_DAY  = 4
LIGHT_SPEED  = 299792.458        # km/s
H0_DEFAULT   = 70.0

PROGRAM_NAME = "SIMSED_operations"

NMAX_WARN_PRINT = 20       # --check: print only the first NMAX_WARN_PRINT warnings
NWARN_PRINTED   = 0        # (all warnings are still counted for the summary)

# ---- globals used by the write-protection logic ----
PROTECT = { 'sndata_root': None, 'sim_dir': None, 'model_dir': None, 'input_files': set() }


def abort(msg):
    sys.exit(f"\n ABORT: {msg}\n")

# =====================================================
#          WRITE PROTECTION
# =====================================================
def real(path):
    return os.path.realpath(os.path.expandvars(os.path.expanduser(path)))

def is_inside(child, parent):
    try:
        return os.path.commonpath([child, parent]) == parent
    except ValueError:
        return False

def init_write_protection(model_dir=None):
    snroot = os.environ.get('SNDATA_ROOT')
    if snroot:
        PROTECT['sndata_root'] = real(snroot)
        # exception: $SNDATA_ROOT/SIM is writable by everyone and is excluded
        # from the public distribution (see backup_SNDATA_ROOT.py)
        PROTECT['sim_dir'] = real(os.path.join(snroot, 'SIM'))
    if model_dir:
        PROTECT['model_dir'] = real(model_dir)

def check_write_path(path):
    """ Abort unless it is safe to write to path (file or directory).
        Called before EVERY creation of a file or directory. """
    r = real(path)
    if PROTECT['sndata_root'] and is_inside(r, PROTECT['sndata_root']) \
       and not is_inside(r, PROTECT['sim_dir']):
        abort(f"refuse to write under $SNDATA_ROOT (public area), "
              f"except under $SNDATA_ROOT/SIM:\n"
              f"          {path}  ->  {r}\n"
              f"          Use --output to select a private directory.")
    if PROTECT['model_dir'] and is_inside(r, PROTECT['model_dir']):
        abort(f"refuse to write inside the input model directory "
              f"(would overwrite input):\n          {path}  ->  {r}")
    if r in PROTECT['input_files']:
        abort(f"refuse to overwrite input file {path}")
    return r

def open_write(path, mode="wt", gz=False):
    check_write_path(path)
    if gz:
        return gzip.open(path, mode, compresslevel=6)
    return open(path, mode)

def make_dir(path):
    check_write_path(path)
    os.makedirs(path, exist_ok=True)

def open_read(path):
    """ read-only open; handles .gz  """
    if path.endswith('.gz'):
        return gzip.open(path, "rt")
    return open(path, "rt")

# =====================================================
#          ARGUMENTS
# =====================================================
def get_args():

    P = argparse.ArgumentParser(
        description="Operations on SIMSED models: check, modify, extract. "
                    "Exactly one of --check --modify --extract is required.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Never writes under $SNDATA_ROOT and never overwrites the "
               "input model (see top of script).")

    # ---- operation (mutually exclusive, required)
    grp = P.add_mutually_exclusive_group(required=True)
    grp.add_argument("--check",   action="store_true",
                     help="check SED time-series and print warnings")
    grp.add_argument("--modify",  action="store_true",
                     help="write modified copy of model (cut, rebin, early_extrap)")
    grp.add_argument("--extract", action="store_true",
                     help="extract spectrum for SED parameters and epoch(s)")

    # ---- common
    P.add_argument("--path_model", required=True, type=str,
                   help="SIMSED/NON1ASED model directory, or a model name "
                        "found in $SNANA_MODELPATH or $SNDATA_ROOT/models/SIMSED")
    P.add_argument("--mxsed", type=int, default=9999,
                   help="max number of SEDs to process")
    P.add_argument("--output", "--outdir", dest="outdir", type=str, default=None,
                   help="output directory, REQUIRED for --modify and --extract "
                        "(no default, so that nothing is written by accident in "
                        "the current directory, e.g. under $SNDATA_ROOT, or by "
                        "parallel jobs into the same place). Never inside "
                        "$SNDATA_ROOT or inside the input model.")
    P.add_argument("--verbose", "-v", action="store_true",
                   help="--check: print one line per SED (default: progress every 10%%)")
    P.add_argument("--clobber", action="store_true",
                   help="allow re-using an existing --output; only files written "
                        "by this script are overwritten (--extract: spectrum "
                        "files are overwritten instead of appended); "
                        "nothing is deleted")

    # ---- check
    g = P.add_argument_group("--check options")
    g.add_argument("--lamrange", nargs=2, type=float, default=[500.0, 25000.0],
                   help="test only this LAM range (default 500 25000)")
    g.add_argument("--box_width", type=float, default=1000.0,
                   help="approx. box-filter width in A (default 1000)")
    g.add_argument("--warn_d2mag", type=float, default=0.5,
                   help="warn if d^2mag/dday^2 exceeds this (default 0.5)")
    g.add_argument("--warn_lastpeak", type=float, default=5.0,
                   help="warn if mag(last)-mag(peak) < this (default 5.0)")
    g.add_argument("--peak_frac", type=float, default=0.05,
                   help="slope test ignores epochs with F < this*Fpeak (default 0.05)")

    # ---- modify
    g = P.add_argument_group(
        "--modify options (order: cut -> rebin -> early_extrap)")
    g.add_argument("--cutwin_day", nargs=2, type=float, default=None,
                   help="keep only lo <= DAY <= hi")
    g.add_argument("--cutwin_lam", nargs=2, type=float, default=None,
                   help="keep only lo <= LAM <= hi")
    g.add_argument("--rebin_day", nargs='+', type=float, action='append',
                   default=None, metavar="N [DAYMIN DAYMAX]",
                   help="keep every Nth DAY bin (counting from the first bin "
                        "in the range), optionally only for DAYMIN<=DAY<=DAYMAX. "
                        "Repeatable (max %d); later ranges override earlier ones; "
                        "bins outside any range are all kept. "
                        "Bins are discarded, never averaged." % MXREBIN_DAY)
    g.add_argument("--rebin_lam", type=int, default=1,
                   help="keep every Nth LAM bin (uniform; default 1)")
    g.add_argument("--early_extrap", type=float, default=None,
                   help="prepend extrapolated early days until "
                        "Flux(early)/Flux(peak) < this value")
    g.add_argument("--no_gzip", action="store_true",
                   help="write plain-text SEDs (default: .gz)")

    # ---- extract
    g = P.add_argument_group("--extract options")
    g.add_argument("--trest", nargs='+', type=str, default=None,
                   help="rest-frame epoch(s) in days")
    g.add_argument("--tlist", type=str, default=None,
                   help="file: <Trest> [specFile laminit lamfinal snrlambin "
                        "snr2000 ... snr10000] per line ( NULL = default name )")
    g.add_argument("--plist", nargs='+', type=float, default=None,
                   help="values of the NPAR SED parameters, in PARNAMES order; "
                        "-999 = ignore that parameter")
    g.add_argument("--par", nargs='+', type=str, default=None, metavar="NAME=VALUE",
                   help="SED parameters by name, e.g. --par beta_max=0.15 logm=-999 "
                        "(every parameter must be given; -999 = ignore)")
    g.add_argument("--lamwin", nargs=2, type=float, default=[1000.0, 20000.0],
                   help="rest-frame LAM window (default 1000 20000)")
    g.add_argument("--z", type=float, default=0.0,
                   help="transform to observer frame at this redshift")
    g.add_argument("--cospar", nargs=3, type=float, default=[0.315, -1.0, 0.0],
                   metavar=("Om", "w0", "wa"),
                   help="flat w0waCDM for distance modulus at --z "
                        "(default LCDM: 0.315 -1 0)")
    g.add_argument("--H0", type=float, default=H0_DEFAULT,
                   help="H0 used for the distance modulus (default 70)")
    g.add_argument("--snr", nargs=2, type=float, default=None,
                   metavar=("SNR", "LAMBIN"),
                   help="ideal obs-frame S/N per LAMBIN (A); adds noise and FLUXERR")
    g.add_argument("--seed", type=int, default=12345,
                   help="random seed for --snr noise (default 12345)")
    g.add_argument("--format", choices=["ascii", "snana"], default="ascii",
                   help="ascii: 2 or 3 columns, no header (default); "
                        "snana: SNANA-style spectrum file (needs --T0)")
    g.add_argument("--T0", type=float, default=None,
                   help="peak MJD for the SNANA-style header")
    g.add_argument("--zeroflux", action="store_true",
                   help="use flux=1e-20 to compute fluxerr where flux is zero")
    g.add_argument("--dump_lam", type=float, default=None,
                   help="print output lines within 2 A of this wavelength")

    if len(sys.argv) == 1:
        P.print_help()
        sys.exit()

    args = P.parse_args()
    args.parser = P
    validate_args(args)
    return args


def validate_args(args):

    P = args.parser
    # options of other operations
    mod_given = any(x is not None for x in
                    [args.cutwin_day, args.cutwin_lam, args.rebin_day, args.early_extrap]) \
                or args.rebin_lam != 1 or args.no_gzip
    ext_given = any(x is not None for x in
                    [args.trest, args.tlist, args.plist, args.par, args.snr, args.T0,
                     args.dump_lam]) or args.z != 0.0
    if args.check and (mod_given or ext_given):
        P.error("--check cannot be combined with --modify or --extract options")
    if args.modify and ext_given:
        P.error("--modify cannot be combined with --extract options")
    if args.extract and mod_given:
        P.error("--extract cannot be combined with --modify options")

    if (args.modify or args.extract) and not args.outdir:
        P.error("--output <directory> is required for --modify and --extract")

    if args.modify:
        if not (args.cutwin_day or args.cutwin_lam or args.rebin_day or
                args.early_extrap or args.rebin_lam != 1):
            P.error("--modify needs at least one of --cutwin_day --cutwin_lam "
                    "--rebin_day --rebin_lam --early_extrap")
        if args.rebin_lam < 1:
            P.error("--rebin_lam must be >= 1")
        args.rebin_day_list = parse_rebin_day(P, args.rebin_day)

    if args.extract:
        if (args.trest is None) == (args.tlist is None):
            P.error("--extract needs exactly one of --trest or --tlist")
        if (args.plist is None) == (args.par is None):
            P.error("--extract needs exactly one of --plist or --par")
        if args.format == "snana" and args.T0 is None:
            P.error("--format snana requires --T0 <peakmjd>")
        if args.snr is not None and (args.snr[0] <= 0 or args.snr[1] <= 0):
            P.error("--snr needs positive SNR and LAMBIN")
        if args.z < 0:
            P.error("--z must be >= 0")

    args.path_model = os.path.expandvars(os.path.expanduser(args.path_model))
    if args.outdir:
        args.outdir = os.path.expandvars(os.path.expanduser(args.outdir))


def parse_rebin_day(P, rebin_day):
    """ return list of (N, daymin, daymax) """
    out = []
    if not rebin_day: return out
    for item in rebin_day:
        if len(item) not in (1, 3):
            P.error("--rebin_day needs 'N' or 'N DAYMIN DAYMAX'")
        n = int(item[0])
        if n != item[0] or n < 1:
            P.error("--rebin_day N must be a positive integer")
        if len(item) == 3:
            out.append((n, item[1], item[2]))
        else:
            out.append((n, -1.0E12, 1.0E12))
    if len(out) > MXREBIN_DAY:
        P.error(f"at most {MXREBIN_DAY} --rebin_day options")
    return out

# =====================================================
#          MODEL / FILE READING
# =====================================================
def resolve_model_path(name):
    """ directory, or name found in $SNANA_MODELPATH or $SNDATA_ROOT/models/SIMSED """
    if os.path.isdir(name):
        return os.path.abspath(name)
    cand = []
    mp = os.environ.get('SNANA_MODELPATH')
    if mp: cand.append(os.path.join(os.path.expandvars(mp), name))
    sr = os.environ.get('SNDATA_ROOT')
    if sr: cand.append(os.path.join(sr, 'models', 'SIMSED', name))
    for c in cand:
        if os.path.isdir(c):
            return c
    abort(f"cannot find model '{name}' (looked for directory, and in {cand})")


def get_model_class(path_model):
    base = os.path.basename(os.path.normpath(path_model))
    if MODEL_CLASS_SIMSED in base:   return MODEL_CLASS_SIMSED
    if MODEL_CLASS_NON1ASED in base: return MODEL_CLASS_NON1ASED
    # fall back on info file
    if os.path.exists(f"{path_model}/SED.INFO"):   return MODEL_CLASS_SIMSED
    if os.path.exists(f"{path_model}/NON1A.LIST"): return MODEL_CLASS_NON1ASED
    abort(f"cannot determine model class (SIMSED or NON1ASED) for {path_model}")


def read_info(path_model, model_class):
    """ read SED.INFO / NON1A.LIST. Return dict:
        scale, errflag, parnames, sed_list (file names as in info file),
        parval (nsed x npar array, SIMSED only) """
    info_file = f"{path_model}/{INFO_FILE_DICT[model_class]}"
    if not os.path.exists(info_file):
        abort(f"cannot find {info_file}")
    keys  = SEDKEY_DICT[model_class]
    iwd   = IWD_DICT[model_class]
    info  = dict(scale=1.0, errflag=0, parnames=[], sed_list=[], parval_str=[],
                 info_file=info_file)
    with open(info_file, "rt") as f:
        for line in f:
            line = line.split('#')[0].strip()
            if not line: continue
            w = line.split()
            key = w[0]
            if key == "FLUX_SCALE:":   info['scale']   = float(w[1])
            if key == "FLUX_ERRFLAG:": info['errflag'] = int(w[1])
            if key == "PARNAMES:":     info['parnames'] = w[1:]
            if key in keys:
                info['sed_list'].append(w[iwd])
                if model_class == MODEL_CLASS_SIMSED:
                    npar = len(info['parnames'])
                    info['parval_str'].append(w[2:2+npar])
    if len(info['sed_list']) == 0:
        abort(f"no SED found in {info_file}")
    if model_class == MODEL_CLASS_SIMSED:
        npar = len(info['parnames'])
        if npar == 0:
            abort(f"no PARNAMES found in {info_file}")
        for i, pv in enumerate(info['parval_str']):
            if len(pv) != npar:
                abort(f"SED #{i+1} has {len(pv)} parameters, expected {npar} in {info_file}")
        info['parval'] = np.array([[float(x) for x in pv] for pv in info['parval_str']])
    return info


def sed_path(path_model, sed_file):
    p = os.path.join(path_model, os.path.basename(sed_file))
    if os.path.exists(p):         return p
    if os.path.exists(p + '.gz'): return p + '.gz'
    abort(f"cannot find SED file {p}[.gz]")


def read_sed_grid(path, errflag=0):
    """ read SED file (DAY LAM FLUX [FLUXERR]) on a regular grid.
        Return day[nday], lam[nlam], flux[nday,nlam], fluxerr[nday,nlam] or None """
    with open_read(path) as f:
        dat = np.loadtxt(f, comments='#', ndmin=2)
    if dat.shape[1] < 3:
        abort(f"{path}: expected at least 3 columns")
    idx = np.lexsort((dat[:, 1], dat[:, 0]))
    dat = dat[idx]
    day = np.unique(dat[:, 0])
    lam = np.unique(dat[:, 1])
    if dat.shape[0] != len(day)*len(lam):
        abort(f"{path}: not a regular DAY x LAM grid "
              f"({dat.shape[0]} rows, {len(day)} days, {len(lam)} wavelengths)")
    flux = dat[:, 2].reshape(len(day), len(lam))
    nnan = np.count_nonzero(~np.isfinite(flux))
    if nnan > 0:
        print(f" WARNING: {nnan} non-finite fluxes in {path} -> set to 0")
        flux = np.nan_to_num(flux, nan=0.0, posinf=0.0, neginf=0.0)
    fluxerr = None
    if errflag and dat.shape[1] >= 4:
        fluxerr = dat[:, 3].reshape(len(day), len(lam))
    return day, lam, flux, fluxerr

# =====================================================
#          --check
# =====================================================
def op_check(args, path_model):

    model_class = get_model_class(path_model)
    if model_class != MODEL_CLASS_SIMSED:
        abort("--check is only for SIMSED models")
    info = read_info(path_model, model_class)
    sed_list = info['sed_list'][:args.mxsed]
    nsed     = len(sed_list)
    lam_lo, lam_hi = args.lamrange

    print(f"   path_model: {path_model}")
    print(f"   Test LAMRANGE: {lam_lo:.1f} to {lam_hi:.1f} A")
    print(f"   Number of SEDs: {nsed}\n")

    nsedwarn = dict(d2=0, lastpeak=0)
    nwarntot = dict(d2=0, lastpeak=0)
    grid_ref = None
    t_start  = time.time()
    nbytes   = 0

    for ised, sed in enumerate(sed_list, start=1):
        path = sed_path(path_model, sed)
        day, lam, flux, fluxerr = read_sed_grid(path, info['errflag'])
        nbytes = max(nbytes, flux.nbytes)

        # grid consistency: LAM grid must be uniform and identical for all SEDs.
        # The DAY grid may differ from SED to SED (e.g. T0-shifted grids).
        if grid_ref is None:
            grid_ref = lam
            dl = np.diff(lam)
            if len(dl) > 0 and np.max(np.abs(dl - dl[0])) > 1.0E-3*abs(dl[0]):
                abort(f"{sed}: LAM bins are not uniform")
        else:
            if len(lam) != len(grid_ref) or not np.allclose(lam, grid_ref):
                abort(f"FATAL: inconsistent LAM binning: {sed} differs from first SED")

        sel = (lam >= lam_lo) & (lam <= lam_hi)
        if not np.any(sel):
            abort(f"no wavelengths of {sed} inside --lamrange")
        lam_use = lam[sel]
        fl      = flux[:, sel] * info['scale']
        if args.verbose:
            print(f"  {sed}  (ised {ised} of {nsed}):   "
                  f"{day[0]:.1f} < DAY < {day[-1]:.1f}     "
                  f"{lam_use[0]:.1f} < LAM < {lam_use[-1]:.1f}")
        elif ised == 1 or ised == nsed or ised % max(1, nsed//10) == 0:
            print(f"  Checked {ised} of {nsed} SEDs  (last: {sed};  "
                  f"{day[0]:.1f} < DAY < {day[-1]:.1f},  "
                  f"{lam_use[0]:.1f} < LAM < {lam_use[-1]:.1f})")

        nwarn_d2, nwarn_lp = check_one_sed(ised, day, lam_use, fl, args, lam)
        if nwarn_d2 > 0: nsedwarn['d2'] += 1
        if nwarn_lp > 0: nsedwarn['lastpeak'] += 1
        nwarntot['d2']       += nwarn_d2
        nwarntot['lastpeak'] += nwarn_lp

    t_read = time.time() - t_start
    print_warning_definitions(args)
    print(f"\n WARNING SUMMARY  (printed {min(NWARN_PRINTED, NMAX_WARN_PRINT)} "
          f"of {NWARN_PRINTED} warnings)")
    print(f" Number of SED files with: ")
    print(f"\t d^2MAG/d^2DAY warning: {nsedwarn['d2']} of {nsed} "
          f"(NwarnTOT={nwarntot['d2']})")
    print(f"\t MAG(LAST)-MAG(PEAK) warning: {nsedwarn['lastpeak']} of {nsed} "
          f"(NwarnTOT={nwarntot['lastpeak']})")
    print(f"\n Read+check time: {t_read:.1f} sec;  "
          f"memory per SED flux table: {nbytes/1.0e6:.1f} MB "
          f"(all SEDs would need {nsed*nbytes/1.0e6:.0f} MB)")
    print("\n Done.")


def print_warning_definitions(args):
    """ remind humans what each WARNING means (printed at end of --check) """
    print(f"""
 WARNING DEFINITIONS
 (each SED is integrated into ~{args.box_width:.0f} A wide box filters; 
  a WARNING is for one box filter of one SED; 'ised' is the SED number in SED.INFO.)

 d^2MAG/d^2DAY :
    Second derivative of the box-filter magnitude vs. DAY, computed from 3
    consecutive DAY bins, is larger than {args.warn_d2mag} mag/day^2.
    Meaning: the light curve is not smooth (bumps, noise, or too coarse DAY bins),
    so interpolation between DAY bins can give wiggles in the simulated light curves.
    Ignored: the rising part (mag decreasing), epochs with flux <= 0, and epochs
    with flux < {args.peak_frac} x peak flux (faint tail is noisy and not important).
    Printed: d^2 = [slope(day2-day3) - slope(day1-day2)] / [mean-day difference],
    DAY of the first bin, and PeakFrac = flux(first bin)/flux(peak).

 MAG(LAST)-MAG(PEAK) :
    mag(last DAY) - mag(peak) is smaller than {args.warn_lastpeak} mag,
    i.e. the flux at the last DAY bin is still above {10**(-0.4*args.warn_lastpeak):.1e} x peak flux.
    Meaning: the SED time series ends too early (or truncates abruptly), so the
    late-time light curve is cut off or must be extrapolated by the simulation.
    Consider extending the model to later DAY, or check the extrapolation options.
""")


def print_warning(text):
    """ print the first NMAX_WARN_PRINT warnings only; caller still counts all """
    global NWARN_PRINTED
    if NWARN_PRINTED < NMAX_WARN_PRINT:
        print(text)
    elif NWARN_PRINTED == NMAX_WARN_PRINT:
        print(f"    ... further WARNINGs are not printed "
              f"(NMAX_WARN_PRINT={NMAX_WARN_PRINT}); see summary for totals")
    NWARN_PRINTED += 1


def check_one_sed(ised, day, lam, flux, args, lam_full):
    """ return number of d2 warnings and lastpeak warnings for this SED """

    # box filters span the requested range (clipped to the SED range), as in the
    # C program; only wavelengths inside the range contribute
    lam_min = max(lam_full[0], args.lamrange[0]);  lam_max = min(lam_full[-1], args.lamrange[1])
    nbox    = max(1, int((lam_max - lam_min)/args.box_width + 0.5))
    lambin  = (lam_max - lam_min)/nbox
    ibox    = np.clip(((lam - lam_min)/lambin).astype(int), 0, nbox-1)
    ndays   = len(day)
    boxflux = np.zeros((nbox, ndays))
    for ib in range(nbox):
        boxflux[ib] = flux[:, ibox == ib].sum(axis=1)

    nwarn_d2 = nwarn_lp = 0
    for ib in range(nbox):
        f      = boxflux[ib]
        fpeak  = f.max()
        flast  = f[-1]
        lo = int(lam_min + lambin*ib);  hi = int(lam_min + lambin*(ib+1))
        wstr = f"WARNING[ised={ised}, {lo}<LAM<{hi}]"
        if fpeak <= 0.0: continue

        # last day versus peak
        if flast <= 0.0: flast = 1.0E-30
        magdif = -2.5*math.log10(flast/fpeak)
        if magdif < args.warn_lastpeak:
            print_warning(f"    {wstr}: mag(Last)-mag(peak)={magdif:.1f} < {args.warn_lastpeak:.1f}")
            nwarn_lp += 1

        # 2nd derivative of mag vs day
        for i in range(ndays-2):
            f0, f1, f2 = f[i], f[i+1], f[i+2]
            if f0 <= 0 or f1 <= 0 or f2 <= 0: continue
            if f0/fpeak < args.peak_frac or f1/fpeak < args.peak_frac: continue
            dd01 = day[i+1]-day[i];  dd12 = day[i+2]-day[i+1]
            s01 = -2.5*math.log10(f1/f0)/dd01
            s12 = -2.5*math.log10(f2/f1)/dd12
            if s01 < 0.0 and s12 < 0.0: continue      # skip rising part
            davg01 = 0.5*(day[i+1]+day[i]);  davg12 = 0.5*(day[i+2]+day[i+1])
            d2 = abs(s12 - s01)/(davg12 - davg01)
            if d2 > args.warn_d2mag:
                print_warning(f"  {wstr}: d^2 = {s12-s01:.2f}/{davg12-davg01:.2f} = {d2:.2f} "
                              f"(DAY={day[i]:.2f}, PeakFrac={f0/fpeak:.2f})")
                nwarn_d2 += 1
    return nwarn_d2, nwarn_lp

# =====================================================
#          --modify
# =====================================================
def op_modify(args, path_model):

    model_class = get_model_class(path_model)
    info        = read_info(path_model, model_class)
    info_base   = INFO_FILE_DICT[model_class]

    basename = os.path.basename(os.path.normpath(path_model))
    outdir   = os.path.abspath(args.outdir)

    if os.path.exists(outdir) and not args.clobber:
        abort(f"output directory exists: {outdir}\n"
              f"          (use --clobber to re-use it; nothing is deleted)")
    make_dir(outdir)                       # includes write-protection check
    print(f"\n Output directory: {outdir}")

    log_file = f"{outdir}/{PROGRAM_NAME}.log"
    f_log    = open_write(log_file, "wt")
    def say(text):
        print(text);  f_log.write(text + "\n");  f_log.flush()

    say(f" Input model: {path_model}  (class {model_class})")
    if args.cutwin_day:   say(f" cutwin_day: {args.cutwin_day}")
    if args.cutwin_lam:   say(f" cutwin_lam: {args.cutwin_lam}")
    for (n, d0, d1) in args.rebin_day_list:
        say(f" rebin_day: keep every {n} bin(s) for {d0} <= DAY <= {d1}")
    if args.rebin_lam > 1: say(f" rebin_lam: keep every {args.rebin_lam} LAM bin(s)")
    if args.early_extrap:  say(f" early_extrap: FluxEarly/FluxPeak < {args.early_extrap}")
    say("")

    sed_list   = info['sed_list']
    nsed       = len(sed_list)
    removed    = set()           # SEDs not written to new info file
    nmod = ncopy = nremove = 0
    nproc = 0

    for sed_orig in sed_list:
        sed = os.path.basename(sed_orig)
        if nproc >= args.mxsed:
            removed.add(sed_orig)
            continue
        nproc += 1
        flag, nd0, nd1, nl0, nl1 = modify_one_sed(args, path_model, sed, outdir, say)

        if flag == FLAG_REMOVE:
            nremove += 1;  removed.add(sed_orig)
            say(f"\t ACTION: Removed {sed}")
        elif flag == FLAG_MODIFY:
            nmod += 1
            say(f"\t ACTION: Modified {sed}  (NDAY {nd0}->{nd1}, NLAM {nl0}->{nl1})")
        else:
            ncopy += 1
            say(f"\t ACTION: Copied {sed} (no change)")

    n_notproc = nsed - nproc
    # new info file (SED names without path; removed SEDs dropped)
    write_info_file(model_class, info['info_file'], outdir, removed)
    say(f"\n Wrote {outdir}/{info_base}")

    if model_class == MODEL_CLASS_NON1ASED:
        for pat in ["SIMGEN*", "SUGGEST*"]:
            for fn in glob.glob(f"{path_model}/{pat}"):
                dest = f"{outdir}/{os.path.basename(fn)}"
                check_write_path(dest)
                shutil.copyfile(fn, dest)
                say(f" Copied {os.path.basename(fn)}")

    say(f"\n SUMMARY:")
    for n, s in [(nmod, 'Modified'), (ncopy, 'Copied'), (nremove, 'Removed')]:
        say(f"   {s:<12} {n} of {nsed} SEDs")
    if n_notproc > 0:
        say(f"   {'Not processed':<12} {n_notproc} of {nsed} SEDs (--mxsed); "
            f"dropped from {info_base}")
    say("   NOTE: SED.BINARY is not copied; regenerate it for the new model.")
    f_log.close()


def write_info_file(model_class, info_file_orig, outdir, removed):
    iwd   = IWD_DICT[model_class]
    keys  = SEDKEY_DICT[model_class]
    out   = []
    with open(info_file_orig, "rt") as f:
        for line in f:
            line = line.rstrip()
            w = line.split('#')[0].split()
            if len(w) > iwd and w[0] in keys:
                sed_orig = w[iwd]
                if sed_orig in removed:
                    continue
                line = line.replace(sed_orig, os.path.basename(sed_orig), 1)
            out.append(line)
    outfile = f"{outdir}/{INFO_FILE_DICT[model_class]}"
    with open_write(outfile, "wt") as f:
        for line in out:
            f.write(line + "\n")


def modify_one_sed(args, path_model, sed, outdir, say):
    """ read one SED (as text lines), modify, write. Return flag and bin counts """

    path = sed_path(path_model, sed)
    comments = []
    rows     = []          # list of (day, lam, flux, line)
    with open_read(path) as f:
        for line in f:
            line = line.rstrip()
            if not line: continue
            if line.lstrip().startswith('#'):
                comments.append(line);  continue
            w = line.split()
            rows.append((float(w[0]), float(w[1]), float(w[2]), line))

    days = sorted(set(r[0] for r in rows))
    lams = sorted(set(r[1] for r in rows))
    nd0, nl0 = len(days), len(lams)
    changed  = False
    say(f"   Process {sed}: NDAY={nd0}  NLAM={nl0}")

    # ---- 1. cut windows
    if args.cutwin_day or args.cutwin_lam:
        keep = []
        for r in rows:
            ok = True
            if args.cutwin_day and not (args.cutwin_day[0] <= r[0] <= args.cutwin_day[1]): ok = False
            if args.cutwin_lam and not (args.cutwin_lam[0] <= r[1] <= args.cutwin_lam[1]): ok = False
            if ok: keep.append(r)
        if len(keep) != len(rows): changed = True
        rows = keep
        if len(rows) == 0:
            say(f"\t cuts remove all rows --> remove SED");  return FLAG_REMOVE, nd0, 0, nl0, 0

    # ---- 2. rebin
    if args.rebin_day_list or args.rebin_lam > 1:
        days_now = sorted(set(r[0] for r in rows))
        lams_now = sorted(set(r[1] for r in rows))
        keep_day = select_day_bins(days_now, args.rebin_day_list)
        keep_lam = set(lams_now[::args.rebin_lam])
        new_rows = [r for r in rows if r[0] in keep_day and r[1] in keep_lam]
        if len(new_rows) != len(rows): changed = True
        rows = new_rows

    # ---- 3. early extrapolation
    if args.early_extrap:
        rows, flag_ex = early_extrap(sed, rows, args.early_extrap, say)
        if flag_ex == FLAG_REMOVE: return FLAG_REMOVE, nd0, 0, nl0, 0
        if flag_ex == FLAG_MODIFY: changed = True

    nd1 = len(set(r[0] for r in rows));  nl1 = len(set(r[1] for r in rows))

    # ---- write (original text of every kept line; only discarded or added)
    gz   = not args.no_gzip
    outf = f"{outdir}/{sed}" + (".gz" if gz else "")
    if sed.endswith('.gz') and gz: outf = f"{outdir}/{sed}"
    with open_write(outf, "wt", gz=gz) as fo:
        for c in comments: fo.write(c + "\n")
        for r in rows:     fo.write(r[3] + "\n")

    return (FLAG_MODIFY if changed else FLAG_COPY), nd0, nd1, nl0, nl1


def select_day_bins(days, rebin_list):
    """ days: sorted list of DAY values. For each range (N,daymin,daymax) keep every
        Nth bin counted from the first bin inside the range. Later ranges override
        earlier ones. Bins outside all ranges are kept. Return set of kept days. """
    factor = {}
    for d in days: factor[d] = None
    pos = {}                                # position within the range that sets d
    for (n, d0, d1) in rebin_list:
        inrange = [d for d in days if d0 <= d <= d1]
        for k, d in enumerate(inrange):
            factor[d] = n;  pos[d] = k
    keep = set()
    for d in days:
        if factor[d] is None or pos[d] % factor[d] == 0:
            keep.add(d)
    return keep


def early_extrap(sed, rows, ratio_target, say):
    """ port of early_extrap() from simsed_modify.py. Return new rows and flag """

    say(f"\n   Check early-epoch extrapolation for {sed}")
    line_dict = {};  day_list = [];  lam_list = [];  flux_by_day = {}
    for (day, lam, flux, line) in rows:
        if day not in line_dict:
            line_dict[day] = [];  flux_by_day[day] = []
            day_list.append(day)
        line_dict[day].append(line);  flux_by_day[day].append((lam, flux))
    day_list.sort()
    if len(day_list) < 3:
        say("\t fewer than 3 days --> cannot extrapolate");  return rows, FLAG_REMOVE

    lam_list  = [x[0] for x in flux_by_day[day_list[0]]]
    flux_integ = {d: sum(abs(x[1]) for x in flux_by_day[d]) for d in day_list}
    day_at_peak = max(flux_integ, key=flux_integ.get)
    day_first   = day_list[0]
    fratio      = flux_integ[day_first]/flux_integ[day_at_peak]
    say(f"\t FluxEarly[{day_first}d] / FluxMax[{day_at_peak}d] = {fratio:.3f}")
    if fratio < ratio_target:
        return rows, FLAG_COPY

    # Wavelengths with flux <= 0 in either of the two bins used for the slope
    # cannot be converted to magnitudes: they are ignored in the slope test and
    # get zero flux in the extrapolated days (simsed_modify.py crashed here).
    def fluxes(d):
        return np.array([x[1] for x in flux_by_day[d]])

    d0, d1, d2 = day_list[0], day_list[1], day_list[2]
    f0, f1, f2 = fluxes(d0), fluxes(d1), fluxes(d2)

    def slope_ok(fa, fb):
        v = (fa > 0) & (fb > 0)
        if not np.any(v): return False, v
        ma = -2.5*np.log10(fa[v]);  mb = -2.5*np.log10(fb[v])
        return bool(np.all(ma - mb >= 0)), v

    ok, valid = slope_ok(f0, f1)
    if not ok:
        ok, valid = slope_ok(f1, f2)
        if not ok:
            say(f" wrong mag-slope in first two phase bins --> cannot extrapolate rise time for {sed}")
            return rows, FLAG_REMOVE
        f0, f1 = f1, f2
        day_list = day_list[1:]
        say(f"\t wrong mag-slope in first phase bin of {sed}; use next bin")
    mag0 = np.zeros(len(f0));  mag1 = np.zeros(len(f0))
    mag0[valid] = -2.5*np.log10(f0[valid]);  mag1[valid] = -2.5*np.log10(f1[valid])

    day0    = day_list[0]
    day_bin = day_list[1] - day_list[0]
    day_early = day0
    fac = 1.0
    new_lines = {}
    niter = 0
    while fratio > ratio_target:
        niter += 1
        if niter > 1000:
            say(f"\t extrapolation does not converge --> cannot extrapolate {sed}")
            return rows, FLAG_REMOVE
        day_early -= day_bin
        day_ratio  = (day0 - day_early)/day_bin * fac
        fac       *= 1.1
        mag_early  = mag0 + (mag0 - mag1)*day_ratio
        fl_extrap  = np.where(valid, np.power(10.0, -0.4*mag_early), 0.0)
        flux_integ[day_early] = float(np.sum(fl_extrap))
        fratio = flux_integ[day_early]/flux_integ[day_at_peak]
        say(f"\t prepend extrap flux at day = {day_early:7.3f}  F/Fpeak={fratio:.3f}")
        new_lines[day_early] = [f"   {day_early:.4f} {lam} {fx:.4e} "
                                for lam, fx in zip(lam_list, fl_extrap)]

    out = []
    for d in sorted(new_lines):                    # ascending day
        for ln in new_lines[d]:
            w = ln.split();  out.append((float(w[0]), float(w[1]), float(w[2]), ln))
    keep_days = set(day_list)
    out += [r for r in rows if r[0] in keep_days]
    return out, FLAG_MODIFY

# =====================================================
#          --extract
# =====================================================
def distance_modulus(z, Om, w0, wa, H0):
    """ flat w0wa-CDM distance modulus (no radiation) """
    if z <= 0.0: return 0.0
    n  = 2001                                   # odd number of points (Simpson)
    zz = np.linspace(0.0, z, n)
    E2 = Om*(1+zz)**3 + (1-Om)*(1+zz)**(3*(1+w0+wa))*np.exp(-3*wa*zz/(1+zz))
    f  = 1.0/np.sqrt(E2)
    h  = z/(n-1)
    integ = h/3.0*(f[0] + f[-1] + 4*f[1:-1:2].sum() + 2*f[2:-1:2].sum())
    dl = (1+z)*LIGHT_SPEED/H0*integ             # Mpc
    return 5.0*math.log10(dl) + 25.0


def read_tlist(args):
    """ return list of epoch dicts """
    epochs = []
    snr_g  = args.snr[0] if args.snr else -101.0
    lbin_g = args.snr[1] if args.snr else 100.0
    if args.trest:
        for s in args.trest:
            epochs.append(dict(str=s, trest=float(s), specfile="NULL",
                               lam0=args.lamwin[0], lam1=args.lamwin[1],
                               snrlambin=lbin_g, snr=[snr_g]*NXSNR))
    else:
        tfile = args.tlist
        PROTECT['input_files'].add(real(tfile))
        if not os.path.exists(tfile): abort(f"cannot open --tlist file {tfile}")
        with open(tfile, "rt") as f:
            for line in f:
                line = line.split('#')[0].strip()
                if not line: continue
                w = line.split()
                e = dict(str=w[0], trest=float(w[0]),
                         specfile=(w[1] if len(w) > 1 else "NULL"),
                         lam0=(float(w[2]) if len(w) > 2 else args.lamwin[0]),
                         lam1=(float(w[3]) if len(w) > 3 else args.lamwin[1]),
                         snrlambin=lbin_g, snr=[snr_g]*NXSNR)
                if len(w) > 4:
                    e['snrlambin'] = float(w[4])
                    if e['snrlambin'] <= 0.0001:
                        abort(f"invalid snrlambin={w[4]} (5th column) in {tfile}")
                for k in range(NXSNR):
                    if len(w) > 5+k: e['snr'][k] = float(w[5+k])
                epochs.append(e)
    if len(epochs) == 0: abort("no epochs found")
    return epochs


def get_par_values(args, info):
    parnames = info['parnames'];  npar = len(parnames)
    if args.plist is not None:
        if len(args.plist) != npar:
            abort(f"--plist has {len(args.plist)} values, model has NPAR={npar}: "
                  f"{' '.join(parnames)}")
        return list(args.plist)
    vals = {}
    for item in args.par:
        if '=' not in item: abort(f"--par item '{item}' is not NAME=VALUE")
        k, v = item.split('=', 1)
        if k not in parnames: abort(f"unknown parameter '{k}'; model has {parnames}")
        vals[k] = float(v)
    missing = [p for p in parnames if p not in vals]
    if missing:
        abort(f"--par: missing {missing}. Give all parameters ({parnames}); use -999 to ignore")
    return [vals[p] for p in parnames]


def find_corners(info, parvals):
    """ multilinear interpolation corners. Return list of (ised, weight) """
    PV   = info['parval']
    npar = PV.shape[1]
    use  = [ip for ip in range(npar) if parvals[ip] != -999.0]
    if not use: abort("all parameters are -999: nothing to select")
    brackets = []
    print()
    for ip in use:
        g = np.unique(PV[:, ip])
        v = parvals[ip]
        eps = 1.0E-8*max(1.0, abs(g[-1]-g[0]))
        if v < g[0]-eps or v > g[-1]+eps:
            abort(f"{info['parnames'][ip]}={v} is outside grid range {g[0]} to {g[-1]}")
        if len(g) == 1:
            brackets.append((g[0], g[0], 0.0))
        else:
            i  = int(np.clip(np.searchsorted(g, v, side='right')-1, 0, len(g)-2))
            fr = (v - g[i])/(g[i+1]-g[i])
            brackets.append((g[i], g[i+1], float(np.clip(fr, 0.0, 1.0))))
        print(f"\t {info['parnames'][ip]:>12} = {v:8.4f} ==> bounded by "
              f"{brackets[-1][0]:.4f} and {brackets[-1][1]:.4f}")
    for ip in range(npar):
        if ip not in use: print(f"\t {info['parnames'][ip]:>12} ==> IGNORE")

    corners = []
    ncorner = 2**len(use)
    wgtsum  = 0.0
    for ic in range(ncorner):
        w = 1.0;  target = {}
        for k, ip in enumerate(use):
            j01 = (ic >> k) & 1
            target[ip] = brackets[k][j01]
            w *= brackets[k][2] if j01 else (1.0 - brackets[k][2])
        if w <= 0.00001: continue
        sumdif = np.zeros(PV.shape[0])
        for ip in use: sumdif += np.abs(PV[:, ip] - target[ip])
        ised = int(np.argmin(sumdif))           # first of the nearest
        corners.append((ised, w));  wgtsum += w
    if abs(wgtsum - 1.0) > 0.001:
        abort(f"corner weights sum to {wgtsum:.4f} (expect 1)")
    print()
    for ised, w in corners:
        print(f"\t CORNER ised={ised+1:4d}  WGT={w:10.6f} ({info['sed_list'][ised]})")
    return corners


def op_extract(args, path_model):

    model_class = get_model_class(path_model)
    if model_class != MODEL_CLASS_SIMSED:
        abort("--extract is only for SIMSED models")
    info    = read_info(path_model, model_class)
    epochs  = read_tlist(args)
    parvals = get_par_values(args, info)
    outdir  = os.path.abspath(args.outdir)
    make_dir(outdir)

    z   = args.z
    z1  = 1.0 + z
    mu  = distance_modulus(z, args.cospar[0], args.cospar[1], args.cospar[2], args.H0)
    rng = np.random.default_rng(args.seed)

    print(f"\n Extract spectrum from '{os.path.basename(path_model)}'")
    for e in epochs: print(f"\t Trest = {e['trest']:8.3f} days")
    for n, v in zip(info['parnames'], parvals):
        print(f"\t {n} = {v}" + ("  ==> IGNORE" if v == -999.0 else ""))
    print(f"\t Rest-frame wavelength = {args.lamwin[0]:.0f} to {args.lamwin[1]:.0f}")
    print(f"\t FLUX_SCALE = {info['scale']:.3e}")
    if z > 0:
        print(f"\t z = {z}   cospar(Om,w0,wa) = {args.cospar}   H0 = {args.H0}"
              f"  ->  mu = {mu:.4f}")

    corners = find_corners(info, parvals)

    # ---- read SEDs for all corners; interpolate flux in SED-parameter space
    # (the DAY grid may differ between SEDs, so each corner SED is interpolated
    #  in time on its own DAY grid; the LAM grid must be the same.)
    lam_ref = None
    sed_day = {};  sed_flux = {};  sed_err = {}
    for ised, w in corners:
        path = sed_path(path_model, info['sed_list'][ised])
        day, lam, flux, fluxerr = read_sed_grid(path, info['errflag'])
        if lam_ref is None:
            lam_ref = lam
        elif len(lam) != len(lam_ref) or not np.allclose(lam, lam_ref):
            abort(f"{info['sed_list'][ised]}: LAM grid differs between SEDs")
        sed_day[ised]  = day
        sed_flux[ised] = flux
        sed_err[ised]  = fluxerr
    wgtsum  = sum(w for _, w in corners)
    has_err = info['errflag'] > 0 and all(sed_err[i] is not None for i, _ in corners)
    lamsel  = (lam_ref >= args.lamwin[0]) & (lam_ref <= args.lamwin[1])
    if not np.any(lamsel): abort("no SED wavelengths inside --lamwin")
    lam_rest = lam_ref[lamsel]
    scale    = info['scale']

    # observer-frame quantities
    nspec = len(epochs)
    first_file_done = {}

    for ep, e in enumerate(epochs, start=1):
        t = e['trest']
        fl  = np.zeros(len(lam_rest));  fle = np.zeros(len(lam_rest))
        for ised, w in corners:
            day_ref = sed_day[ised]
            if t < day_ref[0] or t > day_ref[-1]:
                abort(f"Trest={t} outside epoch range {day_ref[0]} to {day_ref[-1]} "
                      f"of {info['sed_list'][ised]}")
            i  = int(np.clip(np.searchsorted(day_ref, t, side='right')-1, 0, len(day_ref)-2))
            fr = (t - day_ref[i])/(day_ref[i+1]-day_ref[i])
            F = sed_flux[ised][:, lamsel]
            fl += (w/wgtsum)*((1-fr)*F[i] + fr*F[i+1])
            if has_err:
                E = sed_err[ised][:, lamsel]
                fle += (w/wgtsum)*((1-fr)*E[i] + fr*E[i+1])
        fl *= scale;  fle *= scale

        lamstep = lam_rest[1]-lam_rest[0] if len(lam_rest) > 1 else 1.0
        lam_out = lam_rest.copy()

        # ---- observer frame
        if z > 0.0:
            sq = 10.0**(-0.4*mu)
            lam_out = lam_rest*z1
            fl  = fl*sq/z1;  fle = fle*sq/z1
            lamstep *= z1

        # ---- noise
        snr_arr = np.array(e['snr']);  valid = snr_arr > 0
        if np.any(valid):
            snrscale = math.sqrt(lamstep/e['snrlambin'])
            snr_lam  = np.interp(lam_out, SNRLAM[valid], snr_arr[valid])
            snr_spec = snr_lam*snrscale
            F    = fl.copy()
            if args.zeroflux: F[F == 0.0] = ZFLUXVAL
            ferr = np.abs(F/snr_spec)
            ran  = fl + ferr*rng.standard_normal(len(fl))
            with np.errstate(divide='ignore', invalid='ignore'):
                ferr_meas = np.where(F != 0.0, ferr*np.sqrt(np.abs(ran/F)), 0.0)
            fl, fle = ran, ferr_meas
        errflag_ep = has_err or np.any(valid)

        # ---- output
        lam0_obs = z1*e['lam0'];  lam1_obs = z1*e['lam1']
        sel = (lam_out >= lam0_obs) & (lam_out <= lam1_obs)
        write_spectrum(args, outdir, epochs, ep, e, lam_out, fl, fle, sel,
                       errflag_ep, z, first_file_done)

    print(" PROGRAM ENDING GRACEFULLY")


def spec_filename(args, outdir, epochs, ep):
    e = epochs[ep-1]
    if e['specfile'] != "NULL":
        name = e['specfile']
        path = name if os.path.isabs(name) else os.path.join(outdir, name)
    elif len(epochs) == 1 or args.format == "snana":
        path = os.path.join(outdir, "SIMSED.SPEC")
    else:
        path = os.path.join(outdir, f"SIMSED_{e['str']}.SPEC")
    return path


def write_spectrum(args, outdir, epochs, ep, e, lam, fl, fle, sel, errflag, z, done):

    path   = spec_filename(args, outdir, epochs, ep)
    snana  = (args.format == "snana")
    nspec  = len(epochs)
    # First write to a file in this run: overwrite if --clobber, else append if the
    # file exists (C behavior: header lines may be prepared beforehand).
    # Later writes in this run (several epochs, same file) always append.
    if path in done:
        mode = "at"
    elif args.clobber:
        mode = "wt"
    else:
        mode = "at" if os.path.exists(path) else "wt"
    done[path] = True
    word = "Append" if mode == "at" else "Write"
    # (message printed BEFORE the file contents, so that --dump_lam lines come after it)
    print(f" {word} extracted spectrum to : {path}")
    with open_write(path, mode) as f:
        if snana and ep == 1:
            f.write("#============\n# \n# Simulated spectra below.  \n# \n#============\n\n")
            f.write(f"NSPEC: {nspec} \n\n")
            if errflag:
                f.write("NVAR_SPEC: 3\nVARNAMES_SPEC: WAVELENGTH FLUX FLUXERR\n\n")
            else:
                f.write("NVAR_SPEC: 2\nVARNAMES_SPEC: WAVELENGTH FLUX \n\n")
        if snana:
            tobs = e['trest']*(1+z) + args.T0
            f.write("#--------------\n\n")
            f.write(f"SPECNUM: {ep}  \n")
            f.write(f"NSPECBIN_WAVELENGTH: {int(sel.sum())} \n")
            f.write(f"SPECOBSMJD: {tobs:0.3f}  \n")
            f.write("SPECUNITS: STD (erg/s/A/cm^2)  \n\n")

        header = f"SPEC{ep:02d}:" if snana else ""
        for k in np.nonzero(sel)[0]:
            ctmp    = f" {lam[k]:8.2f}  {fl[k]:e}  "
            ctmperr = f"{fle[k]:e}" if errflag else " "
            line    = f"{header} {ctmp} {ctmperr}"
            f.write(line + "\n")
            if args.dump_lam is not None and abs(lam[k]-args.dump_lam) < 2.0:
                print(f"{path} : {line}")
        if snana:
            f.write(f"END_SPEC{ep:02d}:\n\n")
        if snana and ep == nspec:
            f.write("#END:\n")

# =====================================================
#          MAIN
# =====================================================
if __name__ == "__main__":

    args = get_args()
    path_model = resolve_model_path(args.path_model)
    init_write_protection(path_model)
    PROTECT['input_files'].add(real(f"{path_model}/SED.INFO"))

    print(f" Begin {PROGRAM_NAME}")
    if args.check:    op_check(args, path_model)
    if args.modify:   op_modify(args, path_model)
    if args.extract:  op_extract(args, path_model)

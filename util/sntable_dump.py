#!/usr/bin/env python
#
# Created March 2021 by R.Kessler
#   [re-write of perl script sntable_dump.pl]
#
# Re-created again Dec 2026 by Claude 
#   [allow appending npz or text table, and remove obosolete features]
#
#
# Utility to examine and dump analysis info from any SNTABLE:
# ROOT (tree), TEXT (plain or gzipped) or NPZ format.
# The basic functions are
#  - print list of all tables in a ROOT file
#  - print list of all available variables in a table
#  - print number of events in a table (--NEVT)
#  - dump subset of variables for each event into a text file (-v)
#  - append subset of variables to an existing TEXT or NPZ table (-a)
#
# This utility is primarily aimed to extract info from a ROOT file
# and append to a text or npz file.
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Dec 18 2026: REFACTORED VERSION (sntable_dump.py)
#   Pure python: no longer calls sntable_dump.exe or combine_fitres.exe.
#   + reads ROOT with uproot (pip install uproot), TEXT/TEXT.gz/NPZ with sntools_table.py
#   + -a/--append_file works for TEXT or NPZ tables. Rows are matched with
#     key CID+IDSURVEY (CID only if IDSURVEY is missing in either table), because
#     simulations that combine independently generated samples can repeat CIDs.
#     All rows of the append file are kept, in the same order; rows with
#     no match get -999 in the new columns.
#     Output of the append is the same format as the append file (TEXT or NPZ).
#   + HBOOK is no longer supported.
#   + removed options (no longer used): --OBS, --outlier_fit, --outlier_sim,
#     "-format csv", NOHEADER, "-o stdout", IGNORE file.
#     Use the OUTLIER table made by snana.exe or snlc_fit.exe instead
#     (SNTABLE_LIST 'OUTLIER(nsig:0)' gives all observations).
#   When tests are OK:  mv sntable_dump_refac.py sntable_dump.py
#
# Output file names (same as the legacy script):
#   dump  : sntable_dump_<base of input file>.<table>.TEXT    (or -o <outfile>)
#   append: sntable_append_<base of append file>.TEXT         (TEXT append file)
#           sntable_append_<base of append file>.NPZ          (NPZ append file)
#   where <base> = file name up to its first '.'
#
# ===================

import os, sys, argparse, datetime, gzip
from   argparse import Namespace

import numpy as np
import pandas as pd

# use sntools_table.py next to this script first, then $SNANA_DIR/util
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.append(os.path.expandvars("$SNANA_DIR/util"))
import sntools_table as tb

VARNAME_CID      = "CID"      # name of CID column in all output tables
VARNAME_CCID_ROOT= "CCID"     # string CID in ROOT tables (CID is an integer there)
VARNAME_IDSURVEY = "IDSURVEY"
ROWKEY_TEXT      = "SN:"      # row key for dump output
MISSING_VALUE    = -999       # filled in appended columns for rows with no match

FORMAT_ROOT  = "ROOT"
FORMAT_NPZ   = "NPZ"
FORMAT_TEXT  = "TEXT"

OUTFILE_PREFIX_DUMP   = "sntable_dump"
OUTFILE_PREFIX_APPEND = "sntable_append"
OUTFILE_SUFFIX_DUMP   = "TEXT"

# significant digits written to TEXT tables, by precision of the column
FLOAT_FORMAT_64 = "%.12g"    # float64 (e.g., MJD 56547.1010 needs > 9 digits)
FLOAT_FORMAT_32 = "%.7g"     # float32

PROGRAM_NAME = os.path.basename(__file__)

# ===========
def get_args():
    parser = argparse.ArgumentParser()

    msg = "name of table file to examine (ROOT, TEXT, TEXT.gz or NPZ)"
    parser.add_argument("input_table_file", help=msg, nargs="?", default=None)

    msg = "name of table (e.g., SNANA, FITRES, OUTLIER ...). " \
          "Required for ROOT files; if not given, list the tables. " \
          "For TEXT or NPZ the table name is part of the file name."
    parser.add_argument("table_name", help=msg, nargs="?", default=None)

    msg = "list tables in file"
    parser.add_argument("-l", "--list_tables", help=msg, action="store_true")

    msg = "list of variables to extract (comma-sep or space-sep)"
    parser.add_argument("-v", "--varlist", help=msg, nargs='+',
                        type=str, default=None)

    msg = "append varlist to this already existing table file (TEXT or NPZ)"
    parser.add_argument("-a", "--append_file", help=msg, nargs='?',
                        type=str, default=None)

    msg = "output file name for text formatted table"
    parser.add_argument("-o", "--outfile", help=msg, nargs='?',
                        type=str, default=None)

    msg = "Print Number of events in table"
    parser.add_argument("-N", "--NEVT", help=msg, action="store_true")

    msg = "Verbose mode"
    parser.add_argument("-V", "--VERBOSE", help=msg, action="store_true")

    # accepted only to print a clear message
    for opt in [ '-O', '--OBS' ] :
        parser.add_argument(opt, help=argparse.SUPPRESS, action="store_true",
                            dest='OBS')
    parser.add_argument("--outlier_fit", help=argparse.SUPPRESS, nargs=2, default=None)
    parser.add_argument("--outlier_sim", help=argparse.SUPPRESS, nargs=2, default=None)

    # obsolete, ignored: kept so that old command lines still work
    parser.add_argument("--snana_dir", help=argparse.SUPPRESS, type=str, default=None)

    args = parser.parse_args()

    if args.OBS or args.outlier_fit or args.outlier_sim :
        abort(["Options --OBS, --outlier_fit and --outlier_sim are no longer supported.",
               "Make an OUTLIER table with snana.exe or snlc_fit.exe, e.g.,",
               "   SNTABLE_LIST 'OUTLIER(nsig:0)'  (all observations)",
               "and dump it with this script."])

    if args.input_table_file is None and not args.list_tables:
        parser.print_usage()
        abort(["Missing input_table_file"])

    return args
    # end get_args


def abort(msg_list):
    # print message(s) to stderr and exit with non-zero code
    # (submit_batch_jobs checks the exit code)
    if isinstance(msg_list,str): msg_list = [msg_list]
    print("", file=sys.stderr)
    for i, msg in enumerate(msg_list):
        prefix = "ERROR: " if i == 0 else "       "
        print(f"{prefix}{msg}", file=sys.stderr)
    print("", file=sys.stderr)
    sys.stderr.flush()
    sys.exit(2)

def print_elapse_time(t0):
    dt_sec = (datetime.datetime.now() - t0).total_seconds()
    print(f"\t elapse time: {dt_sec} sec")
    sys.stdout.flush()

# ==================================
def get_file_format(input_table_file):

    if not os.path.isfile(input_table_file):
        abort([f"Could not find table file", f"{input_table_file}"])

    # Dec 26 2026: compressed ROOT file is not readable -> abort with
    # informative message instead of failing later to read it as text.
    if input_table_file.lower().endswith('.root.gz'):
        unzipped = input_table_file[:-3]
        abort([f"Cannot read compressed ROOT file: {input_table_file}",
               f"Unzip it first:  gunzip -k {input_table_file}",
               f"and then run on:  {unzipped}"])

    if tb.isfile_root(input_table_file):
        return FORMAT_ROOT
    elif tb.isfile_npz(input_table_file):
        return FORMAT_NPZ
    else:
        return FORMAT_TEXT
    # end get_file_format

def get_base_name(filename):
    # file name without path, up to first dot
    return os.path.basename(filename).split('.')[0]

def parse_varlist(varlist_args):
    # return list of variable names from comma-sep or space-sep arg(s),
    # with CID first and no duplicates
    if varlist_args is None: return None
    words = ' '.join(varlist_args).replace(',',' ').split()
    varlist = [ VARNAME_CID ]
    for w in words:
        if w in [VARNAME_CID, VARNAME_CCID_ROOT] : continue
        if w not in varlist: varlist.append(w)
    return varlist

# ==================================
# ROOT reader (uproot)
# ==================================
def import_uproot():
    try:
        import uproot
    except ImportError:
        abort(["Cannot read ROOT file because python module 'uproot' is missing.",
               "Install with:  pip install uproot"])
    return uproot

def native_array(a):
    # convert big-endian ROOT arrays to native byte order for pandas;
    # convert strings to python str
    a = np.asarray(a)
    if a.dtype.kind == 'O' or a.dtype.kind in 'SU':
        return np.array([ x.decode('utf-8') if isinstance(x,bytes) else str(x)
                          for x in a ], dtype=object)
    return a.astype(a.dtype.newbyteorder('='), copy=False)

def get_root_tables(rootfile):
    uproot = import_uproot()
    with uproot.open(rootfile) as f:
        classnames = f.classnames()
    tables = []
    for key, cls in classnames.items():
        name = key.split(';')[0]
        if cls == 'TTree' and '/' not in name and name not in tables:
            tables.append(name)
    return tables

def open_root_tree(rootfile, table_name):
    uproot = import_uproot()
    tables = get_root_tables(rootfile)
    if table_name not in tables:
        abort([f"Table '{table_name}' not found in {rootfile}",
               f"Available tables: {' '.join(tables)}"])
    f = uproot.open(rootfile)
    return f[table_name]

def root_varnames(tree):
    # CCID (string) is written as CID;  the integer CID is not used.
    names = []
    for k in tree.keys():
        if k == VARNAME_CID : continue
        names.append(VARNAME_CID if k == VARNAME_CCID_ROOT else k)
    if VARNAME_CID not in names and VARNAME_CCID_ROOT not in tree.keys():
        names.insert(0, VARNAME_CID)  # should not happen
    return names

def read_root_columns(rootfile, table_name, varlist):
    # return DataFrame with columns in varlist (CID is the string CCID)
    tree   = open_root_tree(rootfile, table_name)
    branch = set(tree.keys())
    missing = [ v for v in varlist
                if v != VARNAME_CID and v not in branch ]
    if missing:
        abort([f"Variable(s) not found in {table_name} of {rootfile}:",
               f"   {' '.join(missing)}"])
    col_dict = {}
    for v in varlist:
        b = VARNAME_CCID_ROOT if v == VARNAME_CID and VARNAME_CCID_ROOT in branch else v
        col_dict[v] = native_array(tree[b].array(library='np'))
    return pd.DataFrame(col_dict)

# ==================================
# TEXT, NPZ readers (sntools_table.py)
# ==================================
def get_tablefile_varnames(table_file):
    fmt = FORMAT_NPZ if tb.isfile_npz(table_file) else FORMAT_TEXT
    if fmt == FORMAT_NPZ:
        z = np.load(table_file, allow_pickle=True)
        return list(z.files)
    return list(tb.read_table_varnames(table_file))

def read_tablefile_columns(table_file, varlist):
    # return DataFrame of varlist from TEXT/NPZ file.  CID is returned as str.
    avail   = get_tablefile_varnames(table_file)
    missing = [ v for v in varlist if v not in avail ]
    if missing:
        abort([f"Variable(s) not found in {table_file}:", f"   {' '.join(missing)}"])
    df, header = tb.read_table_file(table_file, usecols=varlist)
    df = df[varlist]   # order as requested
    return df

def get_nevt(table_file, fmt, table_name):
    if fmt == FORMAT_ROOT:
        return int(open_root_tree(table_file, table_name).num_entries)
    first = get_tablefile_varnames(table_file)[0]
    return len(read_tablefile_columns(table_file, [first]))

# ==================================
# output
# ==================================
def get_dump_outfile(input_args, table_name):
    if input_args.outfile : return input_args.outfile
    base = get_base_name(input_args.input_table_file)
    return f"{OUTFILE_PREFIX_DUMP}_{base}.{table_name}.{OUTFILE_SUFFIX_DUMP}"

def format_series(s):
    # return list of strings for one column, with precision based on dtype
    k = s.dtype.kind
    if k in 'iu' :  return [ str(x) for x in s ]
    if k == 'f'  :
        fmt = FLOAT_FORMAT_32 if s.dtype.itemsize <= 4 else FLOAT_FORMAT_64
        return [ ('nan' if x != x else fmt % x) for x in s ]
    return [ str(x) for x in s ]

def write_dump_text(df, outfile, input_file, table_name):
    # TEXT table with 'VARNAMES:' and a row key 'SN:' in each row
    # (same style as the dump of sntable_dump.exe)
    with open(outfile, 'wt') as f:
        f.write("# Variables are extracted from \n")
        f.write(f"#   FILE:  {input_file} \n")
        f.write(f"#   TABLE: {table_name} \n")
        f.write("# \n")
        f.write(f"VARNAMES: {' '.join(df.columns)} \n")
        cols = [ format_series(df[c]) for c in df.columns ]
        for i in range(len(df)):
            f.write(ROWKEY_TEXT + " " + " ".join(c[i] for c in cols) + "\n")
    print(f" Wrote {len(df.columns)} columns and {len(df)} rows to {outfile}")
    sys.stdout.flush()

# ==================================
# append
# ==================================
def key_strings(cid, idsurvey):
    # return array of 'CID|IDSURVEY' (or 'CID' if idsurvey is None)
    cid = pd.Series(cid).astype(str).str.strip().to_numpy()
    if idsurvey is None: return cid
    ids = pd.to_numeric(pd.Series(idsurvey), errors='coerce').fillna(-1).astype(np.int64).astype(str).to_numpy()
    return np.char.add(np.char.add(cid.astype(str), '|'), ids.astype(str))

def read_text_table_raw(table_file):
    # read TEXT table without converting values, to preserve the original
    # text of existing columns. Return
    #   head_lines: all lines before VARNAMES (comments, documentation), as written
    #   varnames  : list of names
    #   rowkeys   : list of row keys (e.g. 'SN:')
    #   rows      : list of lists of strings (without row key)
    opener = gzip.open if tb.isfile_gz(table_file) else open
    head_lines, varnames, rowkeys, rows = [], None, [], []
    with opener(table_file, 'rt') as f:
        for line in f:
            if varnames is None:
                if line.startswith('VARNAMES:'):
                    varnames = line.split()[1:]
                else:
                    head_lines.append(line.rstrip('\n'))
                continue
            if line.startswith('#') or len(line.strip()) == 0 : continue
            w = line.split()
            rowkeys.append(w[0])
            rows.append(w[1:])
    if varnames is None:
        abort([f"No VARNAMES key in {table_file}"])
    for i, r in enumerate(rows):
        if len(r) != len(varnames):
            abort([f"Row {i+1} of {table_file} has {len(r)} values, but VARNAMES has {len(varnames)}"])
    return head_lines, varnames, rowkeys, rows

def format_new_columns(df_new):
    # return dict {varname: list of strings} for appended columns
    return { c : format_series(df_new[c]) for c in df_new.columns }

def match_rows(src_df, app_cid, app_idsurvey, input_args, label):
    # src_df: dumped columns (CID [IDSURVEY] + varlist).
    # Return index array into src_df for each appended-file row (-1 if no match).
    use_idsurvey = (app_idsurvey is not None) and (VARNAME_IDSURVEY in src_df.columns)
    src_key = key_strings(src_df[VARNAME_CID], src_df[VARNAME_IDSURVEY] if use_idsurvey else None)
    app_key = key_strings(app_cid, app_idsurvey if use_idsurvey else None)

    keyname = f"{VARNAME_CID}+{VARNAME_IDSURVEY}" if use_idsurvey else VARNAME_CID
    src_index = pd.Index(src_key)
    if not src_index.is_unique:
        ndup = int(src_index.duplicated().sum())
        abort([f"{ndup} duplicate keys ({keyname}) in {input_args.input_table_file}",
               "Cannot append: rows would be ambiguous."])
    pos = src_index.get_indexer(app_key)
    nmiss = int((pos < 0).sum())
    print(f" Match key {keyname}: {len(pos)-nmiss} of {len(pos)} rows of {label} found "
          f"in {input_args.input_table_file}")
    if nmiss > 0:
        print(f"   WARNING: {nmiss} rows have no match; new columns set to {MISSING_VALUE}")
    sys.stdout.flush()
    return pos, keyname

def append_columns(input_args, config):

    input_file  = input_args.input_table_file
    append_file = input_args.append_file
    table_name  = config.table_name
    varlist     = config.varlist           # starts with CID
    if not os.path.isfile(append_file):
        abort([f"Could not find append file", append_file])
    fmt_app = FORMAT_NPZ if tb.isfile_npz(append_file) else FORMAT_TEXT
    if tb.isfile_root(append_file):
        abort(["Append file must be TEXT or NPZ, not ROOT:", append_file])

    # columns to extract: requested variables, plus IDSURVEY for the key
    app_vars = get_tablefile_varnames(append_file)
    want = list(varlist)
    has_idsurvey_app = VARNAME_IDSURVEY in app_vars
    if has_idsurvey_app and VARNAME_IDSURVEY not in want:
        want.append(VARNAME_IDSURVEY)

    if config.format_input_table == FORMAT_ROOT:
        # IDSURVEY may be missing in the ROOT table -> match with CID only
        tree = open_root_tree(input_file, table_name)
        if VARNAME_IDSURVEY in want and VARNAME_IDSURVEY not in tree.keys():
            want.remove(VARNAME_IDSURVEY)
        src = read_root_columns(input_file, table_name, want)
    else:
        avail = get_tablefile_varnames(input_file)
        if VARNAME_IDSURVEY in want and VARNAME_IDSURVEY not in avail:
            want.remove(VARNAME_IDSURVEY)
        src = read_tablefile_columns(input_file, want)

    if input_args.VERBOSE:
        print(f" Read {len(src)} rows of {[c for c in src.columns]} from {input_file}")
        print_elapse_time(config.t0)

    # new variables = requested, except CID (key); existing ones are replaced
    new_vars = [ v for v in varlist if v != VARNAME_CID ]
    base     = get_base_name(append_file)

    if fmt_app == FORMAT_TEXT:
        head_lines, varnames, rowkeys, rows = read_text_table_raw(append_file)
        app_cid = [ r[varnames.index(VARNAME_CID)] for r in rows ]
        app_ids = [ r[varnames.index(VARNAME_IDSURVEY)] for r in rows ] \
                  if VARNAME_IDSURVEY in varnames else None
        pos, keyname = match_rows(src, app_cid, app_ids, input_args, append_file)
        outfile = f"{OUTFILE_PREFIX_APPEND}_{base}.{FORMAT_TEXT}"
    else:
        df_app, header_app = tb.read_table_file(append_file)
        pos, keyname = match_rows(src, df_app[VARNAME_CID],
                                  df_app[VARNAME_IDSURVEY] if has_idsurvey_app else None,
                                  input_args, append_file)
        outfile = f"{OUTFILE_PREFIX_APPEND}_{base}.{FORMAT_NPZ}"

    # new columns aligned with rows of the append file
    matched = pos >= 0
    new_df = pd.DataFrame(index=range(len(pos)))
    for v in new_vars:
        col = src[v].to_numpy()
        if col.dtype.kind in 'iuf':
            vals = np.full(len(pos), MISSING_VALUE, dtype=(col.dtype if col.dtype.kind == "f" else np.int64))
            vals[matched] = col[pos[matched]]
        else:
            vals = np.full(len(pos), str(MISSING_VALUE), dtype=object)
            vals[matched] = col[pos[matched]]
        new_df[v] = vals

    replaced = [ v for v in new_vars if v in (varnames if fmt_app == FORMAT_TEXT else list(df_app.columns)) ]
    if replaced:
        print(f" WARNING: existing columns replaced by values from {input_file}: {' '.join(replaced)}")

    # comments for output header
    varlist_str = ' '.join(new_vars)

    if fmt_app == FORMAT_TEXT:
        newcols = format_new_columns(new_df)
        out_names = list(varnames)
        for v in new_vars:
            if v not in out_names: out_names.append(v)
        with open(outfile, 'wt') as f:
            # APPEND comments at the end of the leading comment block, so that
            # they are seen by tb.read_table_header_text (it stops at the first
            # non-comment line, e.g., the blank line before VARNAMES)
            n_comment = 0
            while n_comment < len(head_lines) and head_lines[n_comment].startswith('#'):
                n_comment += 1
            append_lines = [ "# ",
                             f"# APPEND_VARLIST:   {varlist_str} ",
                             f"# APPEND_SOURCE:    {input_file} ",
                             f"# APPEND_PROGRAM:   {PROGRAM_NAME} " ]
            for line in head_lines[:n_comment] + append_lines + head_lines[n_comment:]:
                f.write(line + "\n")
            f.write(f"VARNAMES:  {' '.join(out_names)} \n")
            for i, r in enumerate(rows):
                vals = list(r)
                for v in new_vars:
                    if v in varnames: vals[varnames.index(v)] = newcols[v][i]
                for v in new_vars:
                    if v not in varnames: vals.append(newcols[v][i])
                f.write(rowkeys[i] + " " + " ".join(vals) + "\n")
    else:
        df_out = df_app.copy()
        for v in new_vars:
            df_out[v] = new_df[v].to_numpy()
        header_out = dict(header_app)
        header_out['APPEND_VARLIST'] = varlist_str
        header_out['APPEND_SOURCE']  = input_file
        header_out['APPEND_PROGRAM'] = PROGRAM_NAME
        tb.write_table_file(df_out, header_out, outfile, verbose=False)

    print(f" Wrote appended table to {outfile}")
    sys.stdout.flush()
    if input_args.VERBOSE:
        print(f" Finished append of {varlist_str}")
        print_elapse_time(config.t0)
    # end append_columns

# ==================================
def list_tables(input_file, fmt):
    if fmt == FORMAT_ROOT:
        tables = get_root_tables(input_file)
        print(f" Tables in {input_file}:")
        for t in tables: print(f"\t{t}")
    else:
        header = tb.read_table_header_npz(input_file) if fmt == FORMAT_NPZ \
                 else tb.read_table_header_text(input_file)
        print(f" Table in {input_file}:  {header.get('TABLE_NAME','(unknown name)')}")
    sys.stdout.flush()

def list_variables(input_file, fmt, table_name):
    if fmt == FORMAT_ROOT:
        names = root_varnames(open_root_tree(input_file, table_name))
    else:
        names = get_tablefile_varnames(input_file)
    print(f" Variables in table {table_name} of {input_file}:")
    for n in names: print(f"\t{n}")
    sys.stdout.flush()

# =========================
# ======= MAIN ============
# =========================

def main():

    input_args = get_args()
    config     = Namespace()
    config.t0  = datetime.datetime.now()

    if input_args.VERBOSE :
        print(f"\n# =============== BEGIN =============== ")
        print(f" Full python command: \n{' '.join(sys.argv)} \n")
        sys.stdout.flush()

    inp = input_args.input_table_file
    config.format_input_table = get_file_format(inp)
    fmt = config.format_input_table
    if input_args.VERBOSE :
        print(f"  Input file format is {fmt}")
        print_elapse_time(config.t0)

    config.table_name = input_args.table_name

    # list tables
    if input_args.list_tables or (config.table_name is None and fmt == FORMAT_ROOT):
        list_tables(inp, fmt)
        sys.exit(0)

    # TEXT or NPZ: table name is in the header; warn if different from user's arg
    if fmt != FORMAT_ROOT:
        header = tb.read_table_header_npz(inp) if fmt == FORMAT_NPZ else tb.read_table_header_text(inp)
        hdr_name = header.get('TABLE_NAME')
        if config.table_name is None : config.table_name = hdr_name
        elif hdr_name and hdr_name != config.table_name:
            print(f" WARNING: table name {config.table_name} is not TABLE_NAME={hdr_name} in {inp}")

    # --NEVT
    if input_args.NEVT:
        nevt = get_nevt(inp, fmt, config.table_name)
        print(f"NEVT:  {nevt} ")      # script-parsable output (submit_batch_jobs)
        sys.stdout.flush()
        sys.exit(0)

    # no variables: list them
    config.varlist = parse_varlist(input_args.varlist)
    if config.varlist is None:
        list_variables(inp, fmt, config.table_name)
        sys.exit(0)

    # append to existing table
    if input_args.append_file:
        append_columns(input_args, config)
        sys.exit(0)

    # dump to text file
    if fmt == FORMAT_ROOT:
        df = read_root_columns(inp, config.table_name, config.varlist)
    else:
        df = read_tablefile_columns(inp, config.varlist)
    outfile = get_dump_outfile(input_args, config.table_name)
    write_dump_text(df, outfile, inp, config.table_name)
    if input_args.VERBOSE:
        print_elapse_time(config.t0)

    return

if __name__ == "__main__":
    main()
    sys.exit(0)

    # === END ===

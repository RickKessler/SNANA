# ==============================================
# Created Nov 29 2026 by R.Kessler
#
# generic utilites to read and write tables;
#   - use file name extension (.gz, .npz, .NPZ, .root) to determine format
#     and to automatically read/write in correctd format
#   - read / write header as well as the primary table
#
# The primary read util read_table_file(table_file), which returns
# a pandas df and header dictionary. The extension is used to 
# automatically determine which format to read.
#
# ==============================================

import os, sys, glob 
import pandas as pd 
import numpy  as np

# =================================================


def print_table_header(table_file):
    # Print header to stdout in human-readable form, using the same
    # layout as the comments in a text FITRES file (e.g., SALT2mu output):
    #   # KEY:           value             <- top-level key
    #   #
    #   # SECTION_XXX:                      <- section; no value
    #   #   KEY:         value             <- indented item in section
    #   #
    # Values are aligned in a single column. Works for text, gzipped text,
    # and NPZ since get_table_header returns the same dictionary structure.

    header = get_table_header(table_file)

    if not header:
        print(f"# No header found in {table_file}")
        return

    # value column: wide enough for longest key, but at least 30
    keys   = list(header.keys())
    for val in header.values():
        if isinstance(val, dict):  keys += list(val.keys())
    width = max(30, max(len(k) for k in keys) + 2)

    print(f"# Header of {table_file}")
    print("#")

    prev_blank = True   # avoid doubled '#' lines
    for key, val in header.items():
        if isinstance(val, dict):
            if not prev_blank:  print("#")
            print(f"# {key}:")
            for k, v in val.items():
                print(f"#   {(k + ':').ljust(width)}{v}".rstrip())
            print("#")
            prev_blank = True
        else:
            print(f"# {(key + ':').ljust(width)}{val}".rstrip())
            prev_blank = False

    return

def get_table_header(table_file):
    if isfile_npz(table_file):
        header_dict = read_table_header_npz(table_file)
    else:
        header_dict = read_table_header_text(table_file)

    return header_dict

def read_table_file(table_file, usecols=None, nrows=None):

    # read table file into pandas table;
    # check if reading NPZ, TEXT, gzipped TEXT
    # Follow what Claude did in sntable_cat.py, but don't need
    # all the col-length checking. May need to return header at some point?
    #
    # Optional args to reduce memory:
    #   usecols : list of column names to read (default = all columns)
    #   nrows   : max number of rows to read   (default = all rows)

    if isfile_npz(table_file):
        z = np.load(table_file, allow_pickle=True)
        col_dict = {}
        if usecols is None:
            keys = z.files
        else:
            missing = [c for c in usecols if c not in z.files]
            if missing:
                raise ValueError(f"usecols not found in {table_file}: {missing}")
            keys = list(usecols)
        for key in keys:   # NPZ is lazy: unused columns are never loaded
            arr  = z[key]
            if nrows is not None:
                arr = arr[:nrows]
            if arr.dtype.kind == 'S':  # fix string with b' in front
                arr = np.char.strip(np.char.decode(arr, 'utf-8'))
            col_dict[key] = arr
        df = pd.DataFrame(col_dict)
        header_dict = read_table_header_npz(table_file)
    else:
        compress = 'gzip' if isfile_gz(table_file) else None
        skiprows = get_skiprows_doc(table_file)  # skip DOCUMENTATION block
        df       = pd.read_csv(table_file, comment="#", compression=compress,
                               sep=r'\s+', skiprows=skiprows,
                               usecols=usecols, nrows=nrows)
        header_dict = read_table_header_text(table_file)
    # - - - -
    return df, header_dict

def read_table_varnames(table_file):
    
    # Determine file format of table_file, then read and return list of variables.
    # For text format, the list follows VARNAMES key. For NPZ, the list is all
    # column names. Do not read the table.

    varnames_list = []

    if isfile_npz(table_file):
        import numpy as np
        # np.load on NPZ is lazy: only the zip directory is read here,
        # not the arrays themselves.
        with np.load(table_file, allow_pickle=True) as z:
            varnames_list = list(z.files)
    else:
        import gzip
        opener = gzip.open if isfile_gz(table_file) else open
        with opener(table_file, 'rt') as f:
            for line in f:
                body = line.lstrip('#').strip()
                if body.startswith('VARNAMES:'):
                    varnames_list = body.split(':', 1)[1].split()
                    break

    return varnames_list

# - - - - -
def get_skiprows_doc(table_file):

    # If the text table starts with a block
    #     DOCUMENTATION:
    #       ...
    #     DOCUMENTATION_END:
    # return the number of lines to skip (through DOCUMENTATION_END),
    # for the skiprows argument of pd.read_csv. Return 0 if there is
    # no such block. DOCUMENTATION must appear within the first
    # NLINE_DOC_SEARCH lines, in case of accidental blank lines.
    import gzip

    NLINE_DOC_SEARCH = 5
    opener   = gzip.open if isfile_gz(table_file) else open
    found_doc = False
    with opener(table_file, 'rt') as f:
        for n, line in enumerate(f, start=1):
            word = line.strip()
            if word.startswith('DOCUMENTATION_END'):
                return n if found_doc else 0
            if word.startswith('DOCUMENTATION'):
                found_doc = True
            elif not found_doc and n >= NLINE_DOC_SEARCH:
                return 0   # no DOCUMENTATION in first lines
    return 0   # no DOCUMENTATION_END found: don't skip anything

# - - - - -
def isfile_npz(fname):
    return str(fname).lower().endswith('.npz')

def isfile_gz(fname):
    return str(fname).lower().endswith('.gz')

def isfile_root(fname):
    return str(fname).lower().endswith('.root')


# - - - - -
def read_table_header_npz(table_file):

    # Return dictionary of {KEY: value} for all keys in the header.
    # For NPZ, the header is a JSON dictionary stored in the
    # zip-archive comment (see sntable_cat.py). Values are stripped
    # strings; a SECTION_XXX key has a nested dictionary as value.
    import json, zipfile

    header = {}
    try:
        comment = zipfile.ZipFile(table_file).comment.decode('utf-8')
        raw     = json.loads(comment or '{}')
    except Exception:
        return header   # no header, or comment is not valid JSON

    for key, val in raw.items():
        key = key.strip().rstrip(':')
        if not key:  continue
        if isinstance(val, dict):
            header[key] = { k.strip().rstrip(':'): str(v).strip()
                            for k, v in val.items() }
        else:
            header[key] = str(val).strip()

    return header

def read_table_header_text(table_file):

    # Return dictionary of {KEY: value} for all keys in the header
    # of a text or gzipped-text table, where header lines are
    # '# KEY: value'. Same structure as read_table_header_npz:
    # a key with no value (e.g., '# SECTION_CUTWIN:') starts a section,
    # and the indented lines that follow ('#   CUTWIN(x1ERR): ...')
    # go into a nested dictionary. A bare '#' line ends the section.
    # List items ('#   - file') and free-text comments without a key
    # are ignored. Reading stops at the first non-comment line.
    import gzip

    opener  = gzip.open if isfile_gz(table_file) else open
    header  = {}
    section = None    # name of current section, if any

    with opener(table_file, 'rt') as f:
        for line in f:
            if not line.startswith('#'):  break   # end of header

            body = line.lstrip('#').strip()
            if body == '':  section = None; continue   # end of section

            indented = line.startswith('#  ')
            if indented and body[:1] in '+-':  continue
            if ':' not in body:  continue

            key, val = body.split(':', 1)
            key, val = key.strip(), val.strip()
            if not key or ' ' in key:  continue

            if indented and section is not None:
                header[section][key] = val
            elif val == '':
                section = key
                header[key] = {}
            else:
                section = None
                header[key] = val

    return header


def get_format_extension(wildcard):

    # Created Nov 24 2026 by R.Kessler
    # Return extension/suffix indicating format.

    suffix_list = [ 'NPZ', 'npz', 'gz', 'root', 'ROOT' ]
    suf_list = []
    for suf in suffix_list:
        n = len(glob.glob(f"{wildcard}.{suf}"))
        if n > 0:  suf_list.append(suf)

    # - - - - -
    n_suf   = len(suf_list)
    suf_out = None

    if n_suf == 1:
        suf_out = suf_list[0]
    elif n_suf > 1:
        log_assert(False, ["Found invalid suffix mix of {suf_list} for", wildcard ] )

    return suf_out
                


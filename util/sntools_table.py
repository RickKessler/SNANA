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
# The primary write util is write_table_file(df, header, table_file)
#
# ==============================================

import os, sys, glob 
import pandas as pd 
import numpy  as np

# =================================================


def write_table_file(df, header, table_file, verbose=True):

    # write table df and header to table_file.
    # Use suffix of table_file to determine format.

    # NPZ : one array per column; header is a JSON dictionary stored in
    #       the zip-archive comment (read by read_table_header_npz).
    # TEXT: '# KEY: value' header lines, '# VARNAMES:' line, column-name
    #       line, then one row per line. Gzipped if suffix is .gz
    #       (read by read_table_file / read_table_header_text).
    #
    # header : dictionary {KEY: value}; a dictionary value is a section.
    #          May be None or empty.

    header = header or {}


    if isfile_npz(table_file):
        import json, zipfile

        col_dict = {}

        for col in df.columns:
            arr = df[col].to_numpy()
            if arr.dtype.kind == 'O':  arr = arr.astype(str)  # avoid pickle
            col_dict[str(col)] = arr
        # Dec 18 2026: write to an open file object. If a file NAME is passed,
        # np.savez appends '.npz' when the name does not end with lower-case '.npz',
        # so a name ending in '.NPZ' was written as 'xxx.NPZ.npz'.
        with open(table_file, 'wb') as fnpz:
            np.savez_compressed(fnpz, **col_dict)

        if not os.path.isfile(table_file):
            sys.exit(f"ERROR: could not write {table_file}")

        with zipfile.ZipFile(table_file, 'a') as zf:
            zf.comment = json.dumps(header).encode('utf-8')

    else:
        import gzip
        opener = gzip.open if isfile_gz(table_file) else open

        # value column: wide enough for longest key, but at least 30
        keys = list(header.keys())
        for val in header.values():
            if isinstance(val, dict):  keys += list(val.keys())
        width = max([30] + [len(str(k)) + 2 for k in keys])

        varnames = [str(c) for c in df.columns]

        with opener(table_file, 'wt') as f:
            for key, val in header.items():
                if isinstance(val, dict):
                    f.write("#\n")
                    f.write(f"# {key}:\n")
                    for k, v in val.items():
                        f.write(f"#   {(str(k) + ':').ljust(width)}{v}".rstrip() + "\n")
                    f.write("#\n")
                else:
                    f.write(f"# {(str(key) + ':').ljust(width)}{val}".rstrip() + "\n")

            f.write(f"# VARNAMES: {' '.join(varnames)}\n")
            f.write(' '.join(varnames) + "\n")
            df.to_csv(f, sep=' ', header=False, index=False, na_rep='nan')

    # - - - - - 
    if verbose:
        ncol = len(df.columns)
        nrow = len(df)
        print(f" Write {ncol} columns and {nrow} rows to {table_file}")

    return

def print_table_header(table_file):
    # Print header to stdout in human-readable form, using the same
    # layout as the comments in a text FITRES file (e.g., SALT2mu output):
    #   # KEY:           value             <- top-level key
    #   #
    #   # SECTION_XXX:                      <- section; no value
    #   #   KEY:         value             <- indented item in section
    #   #
    # Values are aligned in a single column. Works for text, gzipped text,
    # and NPZ since read_table_header returns the same dictionary structure.

    header = read_table_header(table_file)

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
                if isinstance(v, list):   # e.g., DOCUMENTATION NOTES: one item per line
                    print(f"#   {k}:")
                    for item in v:
                        if isinstance(item, dict):   # e.g., VERSIONS
                            for i, (kk, vv) in enumerate(item.items()):
                                lead = '-' if i == 0 else ' '
                                print(f"#     {lead} {(kk + ':').ljust(width-4)}{vv}".rstrip())
                        else:
                            print(f"#     - {item}")
                else:
                    print(f"#   {(k + ':').ljust(width)}{v}".rstrip())
            print("#")
            prev_blank = True
        else:
            print(f"# {(key + ':').ljust(width)}{val}".rstrip())
            prev_blank = False

    return

def read_table_header(table_file):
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
        varnames, skiprows = get_varnames_keyed(table_file)
        if varnames is not None:
            # SNANA-style table: 'VARNAMES: v1 v2 ...' line and each row
            # starts with a key (SN:, GAL:, ...). Ignore both; the
            # first (key) column is never returned.
            names = ['_ROWKEY'] + varnames
            if usecols is not None:  usecols = list(usecols)
            else:                    usecols = varnames
            df = pd.read_csv(table_file, comment="#", compression=compress,
                             sep=r'\s+', skiprows=skiprows, header=None,
                             names=names, usecols=usecols, nrows=nrows)
        else:
            skiprows = get_skiprows_doc(table_file)  # skip DOCUMENTATION block
            df       = pd.read_csv(table_file, comment="#", compression=compress,
                                   sep=r'\s+', skiprows=skiprows,
                                   usecols=usecols, nrows=nrows)
        header_dict = read_table_header_text(table_file)
    # - - - -
    return df, header_dict

def get_varnames_keyed(table_file):

    # Detect SNANA-style text table with a non-commented line
    #     VARNAMES: v1 v2 ...
    # followed by rows that each start with a key (SN:, GAL:, ...).
    # Return (varnames, skiprows), where skiprows is the list of line
    # numbers (0-based) to skip: everything through the VARNAMES line (this
    # includes any DOCUMENTATION block) plus non-row lines between
    # VARNAMES and the first row (e.g., 'NVAR:', 'n0_Sersic: 0.5').
    # A row is the first line with NVAR+1 words.
    # Return (None, None) if there is no such VARNAMES line, e.g., for a
    # table with plain column-name line or only '# VARNAMES:' comment.
    import gzip

    opener    = gzip.open if isfile_gz(table_file) else open
    varnames  = None
    in_doc    = False
    skip      = []
    with opener(table_file, 'rt') as f:
        for n, line in enumerate(f):
            word = line.strip()
            if varnames is None:
                skip.append(n)
                if word.startswith('DOCUMENTATION_END'):  in_doc = False
                elif word.startswith('DOCUMENTATION'):    in_doc = True
                elif in_doc or word.startswith('#') or word == '':  pass
                elif word.startswith('VARNAMES:'):
                    varnames = word.split(':', 1)[1].split()
                else:
                    return None, None   # first data-like line is not VARNAMES
                continue

            # after VARNAMES: skip lines until the first row
            if word == '' or word.startswith('#'):  continue
            if len(word.split()) == len(varnames) + 1:  break   # first row
            skip.append(n)

    if varnames is None:  return None, None
    return varnames, skip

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
def get_table_format(table_file):

    # Created Dec 18 2026 by R.Kessler
    # Return string indicating format of file.

    if isfile_root(table_file):
        return 'ROOT'
    elif isfile_npz(table_file):
        return 'NPZ'
    else:
        return 'TEXT'

    return None

def isfile_npz(fname):
    return str(fname).lower().endswith('.npz')

def isfile_gz(fname):
    return str(fname).lower().endswith('.gz')

def isfile_text(fname):
    return str(fname).lower().endswith('text')

def isfile_root(fname):
    return str(fname).lower().endswith('.root')


# - - - - -
def _clean_header_val(v):
    # Strip strings; keep lists as lists (recursively) and dicts as dicts.
    if isinstance(v, list):  return [ _clean_header_val(x) for x in v ]
    if isinstance(v, dict):
        return { k.strip().rstrip(':'): _clean_header_val(x) for k, x in v.items() }
    return str(v).strip()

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
            # keep lists (e.g., DOCUMENTATION NOTES) and their dict items
            # as lists, so that they match read_table_header_text
            header[key] = { k.strip().rstrip(':'): _clean_header_val(v)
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
    #
    # A DOCUMENTATION block (not commented; see get_skiprows_doc)
    #     DOCUMENTATION:
    #         PURPOSE: ...
    #         NOTES:
    #         - note 1
    #         VERSIONS:
    #         - DATE: Oct 2022
    #           AUTHORS: ...
    #     DOCUMENTATION_END:
    # is read by read_table_doc and stored as header['DOCUMENTATION'].
    # It must appear within the first NLINE_DOC_SEARCH lines.
    import gzip

    NLINE_DOC_SEARCH = 5
    opener  = gzip.open if isfile_gz(table_file) else open
    header  = {}
    section = None    # name of current section, if any

    with opener(table_file, 'rt') as f:
        for n, line in enumerate(f, start=1):
            word = line.strip()
            if word.startswith('DOCUMENTATION') and not word.startswith('DOCUMENTATION_END'):
                header['DOCUMENTATION'] = read_table_doc(f)
                section = None
                continue
            if word == '' and n < NLINE_DOC_SEARCH and 'DOCUMENTATION' not in header:
                continue   # tolerate accidental blank lines before DOC block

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


def read_table_doc(f):

    # Read the lines of a DOCUMENTATION block from open file f, which is
    # positioned just after the 'DOCUMENTATION:' line; stop after
    # 'DOCUMENTATION_END:'. Return a dictionary:
    #   'KEY: value'                -> {KEY: 'value'}
    #   'KEY:' + '- item' lines     -> {KEY: [item, ...]}
    #   '- SUBKEY: v' items, with deeper-indented 'KEY2: v2' lines
    #                               -> list item is a dict {SUBKEY: v, KEY2: v2}
    # Lines without a key (e.g., wrapped text) continue the previous value.
    import re

    key_pat  = re.compile(r'^([A-Za-z_][\w()+\-]*):\s*(.*)$')
    doc      = {}
    cur_key  = None   # current top-level key
    dash_ind = 0      # indentation of the '-' of the last list item

    for line in f:
        s = line.strip()
        if s.startswith('DOCUMENTATION_END'):  break
        if s == '' or s.startswith('#'):  continue
        indent = len(line) - len(line.lstrip())

        if s.startswith('-'):    # list item of cur_key
            if cur_key is None:  continue
            item = s[1:].strip()
            if not isinstance(doc[cur_key], list):  doc[cur_key] = []
            dash_ind = indent
            m = key_pat.match(item)
            if m:    doc[cur_key].append({m.group(1): m.group(2).strip()})
            else:    doc[cur_key].append(item)
            continue

        m = key_pat.match(s)
        last = doc[cur_key][-1] if isinstance(doc.get(cur_key), list) and doc[cur_key] else None
        if m and isinstance(last, dict) and indent > dash_ind:
            last[m.group(1)] = m.group(2).strip()      # extra key in list item
        elif m and (indent <= dash_ind or last is None):
            cur_key = m.group(1)                       # new top-level key
            doc[cur_key] = m.group(2).strip()
            dash_ind = 0
        elif cur_key is not None:                      # wrapped text
            val = doc[cur_key]
            if isinstance(val, list) and val:
                if isinstance(val[-1], dict):
                    k = list(val[-1])[-1];  val[-1][k] = (val[-1][k] + ' ' + s).strip()
                else:
                    val[-1] = (val[-1] + ' ' + s).strip()
            elif isinstance(val, str):
                doc[cur_key] = (val + ' ' + s).strip()

    return doc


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
                


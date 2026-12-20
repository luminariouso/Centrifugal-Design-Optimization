#!/usr/bin/env python3
"""Static checks for the MATLAB package: block balance, call arity, option names."""
import re, sys, os, glob

PKG = sys.argv[1]
files = sorted(glob.glob(os.path.join(PKG, "*.m")))
problems = []

def strip_code(line, keep_strings=True):
    """Remove the comment tail. Optionally also blank out string contents
    (needed for block-balance, where a keyword inside a string must not count)."""
    out, i, n, instr = [], 0, len(line), False
    while i < n:
        ch = line[i]
        if instr:
            if ch == "'":
                if i + 1 < n and line[i+1] == "'":
                    if keep_strings: out.append("''")
                    i += 2; continue
                instr = False
                if keep_strings: out.append(ch)
                i += 1; continue
            if keep_strings: out.append(ch)
            i += 1; continue
        if ch == "'":
            # transpose vs string-start: transpose follows ident/)/]/}/.
            prev = out[-1] if out else ''
            if prev.isalnum() or prev in "_)]}.":
                out.append(ch); i += 1; continue
            instr = True
            if keep_strings: out.append(ch)
            i += 1; continue
        if ch == '%':
            break
        if ch == '.' and line[i:i+3] == '...':
            break
        out.append(ch); i += 1
    return ''.join(out)

KW = re.compile(r'\b(function|if|for|while|switch|try|parfor|end)\b')

def balance(path):
    depth_block = 0
    for raw in open(path, encoding='utf-8', errors='replace'):
        code = strip_code(raw, keep_strings=False)
        pdep, i = 0, 0
        while i < len(code):
            c = code[i]
            if c in '({[': pdep += 1
            elif c in ')}]': pdep -= 1
            m = KW.match(code, i)
            if m and (i == 0 or not (code[i-1].isalnum() or code[i-1] == '_')):
                tok = m.group(1)
                if tok == 'end':
                    if pdep == 0: depth_block -= 1
                else:
                    depth_block += 1
                i = m.end(); continue
            i += 1
    return depth_block

# ---- signatures of package functions ----
sig = {}   # name -> (n_positional, has_varargin, outputs)
for f in files:
    name = os.path.splitext(os.path.basename(f))[0]
    txt = open(f, encoding='utf-8', errors='replace').read()
    txt = txt.replace('...\n', ' ')
    m = re.search(r'^\s*function\s+(?:\[([^\]]*)\]|([\w.]+))?\s*=?\s*(\w+)\s*\(([^)]*)\)',
                  txt, re.M)
    if m and m.group(3) == name:
        args = [a.strip() for a in m.group(4).split(',') if a.strip()]
        has_va = 'varargin' in args
        npos = len([a for a in args if a != 'varargin'])
        outs = m.group(1) or m.group(2) or ''
        nout = len([o for o in outs.split(',') if o.strip()]) if outs else 0
        sig[name] = (npos, has_va, nout)

# ---- option names declared per function ----
opts = {}
for f in files:
    name = os.path.splitext(os.path.basename(f))[0]
    txt = open(f, encoding='utf-8', errors='replace').read()
    opts[name] = set(re.findall(r"addParameter\(\s*'([^']+)'", txt))

# ---- block balance ----
for f in files:
    b = balance(f)
    if b != 0:
        problems.append(f"BALANCE  {os.path.basename(f)}: block depth {b:+d} (want 0)")

# ---- scripts: executable code after a local function definition ----
# MATLAB requires local functions to come LAST in a script file. Code after
# them is a hard syntax error ("Function definitions in a script must appear
# at the end of the file"), so the file will not run at all.
for f in files:
    lines = open(f, encoding='utf-8', errors='replace').read().split('\n')
    first = None
    for l in lines:
        c = strip_code(l, keep_strings=False).strip()
        if c:
            first = c; break
    if first is None or first.startswith('function'):
        continue                      # it's a function file, not a script
    depth, seen_fn, fn_line = 0, False, 0
    for ln, raw in enumerate(lines, 1):
        c = strip_code(raw, keep_strings=False).strip()
        if not c:
            continue
        if re.match(r'^function\b', c):
            seen_fn, fn_line, depth = True, ln, 1
            continue
        for m in KW.finditer(c):
            depth += -1 if m.group(1) == 'end' else 1
        if seen_fn and depth <= 0 and not re.match(r'^end\b', c):
            problems.append(
                f"SCRIPT   {os.path.basename(f)}: executable code at line {ln} comes AFTER "
                f"the local function at line {fn_line} -- MATLAB requires local functions last")
            break

# ---- calls made by the new orchestration files ----
NEW = {'meanlineConfig', 'meanlineSolve', 'meanlineReport', 'runMeanline', 'impellerThroat', 'throatGeometry', 'designPoint',
       'runTests', 'sweep', 'thermoCalc', 'impellerGeometry', 'bladeThickness'}
for f in files:
    base = os.path.splitext(os.path.basename(f))[0]
    if base not in NEW:
        continue
    txt = open(f, encoding='utf-8', errors='replace').read()
    txt = re.sub(r'\.\.\.\s*\n', ' ', txt)
    lines = [strip_code(l) for l in txt.split('\n')]
    joined = '\n'.join(lines)
    for callee in sig:
        if callee == base:
            continue
        for m in re.finditer(r'(?<![\w.])' + callee + r'\s*\(', joined):
            # extract the balanced argument list
            i = m.end(); dep = 1; start = i
            while i < len(joined) and dep:
                if joined[i] in '({[': dep += 1
                elif joined[i] in ')}]': dep -= 1
                i += 1
            argstr = joined[start:i-1]
            # split on top-level commas
            args, dep, cur = [], 0, ''
            for ch in argstr:
                if ch in '({[': dep += 1
                elif ch in ')}]': dep -= 1
                if ch == ',' and dep == 0:
                    args.append(cur.strip()); cur = ''
                else:
                    cur += ch
            if cur.strip(): args.append(cur.strip())
            npos, has_va, _ = sig[callee]
            n = len(args)
            if n < npos:
                problems.append(
                    f"ARITY    {base} -> {callee}: {n} args given, {npos} positional required")
            elif n > npos and not has_va:
                problems.append(
                    f"ARITY    {base} -> {callee}: {n} args given, only {npos} accepted (no varargin)")
            # name/value check for the trailing pairs
            if has_va and n > npos and callee in opts and opts[callee]:
                tail = args[npos:]
                if any(a.endswith('{:}') for a in tail):
                    continue
                for k in range(0, len(tail) - 1, 2):
                    tok = tail[k]
                    mm = re.fullmatch(r"'([^']+)'", tok)
                    if mm and mm.group(1) not in opts[callee]:
                        problems.append(
                            f"OPTION   {base} -> {callee}: unknown option '{mm.group(1)}'")

print(f"checked {len(files)} files\n")
if problems:
    for p in sorted(set(problems)):
        print(p)
    print(f"\n{len(set(problems))} problem(s)")
    sys.exit(1)
print("no problems found")

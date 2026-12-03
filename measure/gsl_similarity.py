"""Token similarity of R-INLA's bfgs3.c/bfgs4.c functions with GSL's multimin
sources (notes/LICENSING_EVIDENCE.md, section 1): each function's tokens,
comments dropped, after renaming bfgs3/bfgs4 to bfgs2 and fminn to fmin,
compared with difflib. Functions whose header and body are separated by a
comment (GSL's `slope`) are skipped.

    python3 gsl_similarity.py <gsl-2.8/multimin> <r-inla/gmrflib/bfgs3.c>
"""
import re, sys, difflib
def functions(path):
    src = open(path).read()
    out = {}
    # function header: name followed by ( at start of a line, possibly after "static <type> "
    for m in re.finditer(r'^(?:static\s+)?(?:[a-z_]+\s+\**)?\s*([a-z_0-9]+)\s*\(([^;{]*?)\)\s*\{', src, re.M | re.S):
        name = m.group(1)
        if name in ('if', 'while', 'for', 'switch'):
            continue
        start = m.start()
        i = src.index('{', m.end() - 1)
        depth = 0
        for j in range(i, len(src)):
            if src[j] == '{': depth += 1
            elif src[j] == '}':
                depth -= 1
                if depth == 0: break
        line0 = src.count('\n', 0, start) + 1
        line1 = src.count('\n', 0, j) + 1
        out[name] = (src[start:j+1], line0, line1)
    return out
def tokens(s, renames):
    s = re.sub(r'/\*.*?\*/', ' ', s, flags=re.S)  # drop comments for the token measure
    s = re.sub(r'//[^\n]*', ' ', s)
    for a, b in renames: s = s.replace(a, b)
    return re.findall(r'[A-Za-z_][A-Za-z_0-9]*|\d+\.?\d*(?:[eE][-+]?\d+)?|\S', s)
gsl_dir, rinla = sys.argv[1], sys.argv[2]
gsl = {}
for f in ('vector_bfgs2.c', 'linear_minimize.c', 'linear_wrapper.c'):
    for k, v in functions(gsl_dir + '/' + f).items(): gsl[k] = (f,) + v
r = functions(rinla)
ren = [('fminn', 'fmin'), ('bfgs3_wrapper_t', 'wrapper_t'), ('bfgs4_wrapper_t', 'wrapper_t'), ('vector_bfgs3', 'vector_bfgs2'), ('vector_bfgs4', 'vector_bfgs2')]
for name, (body, l0, l1) in r.items():
    key = name.replace('vector_bfgs3', 'vector_bfgs2').replace('vector_bfgs4', 'vector_bfgs2')
    if key not in gsl: continue
    f, gbody, g0, g1 = gsl[key]
    a, b = tokens(gbody, ren), tokens(body, ren)
    sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
    print(f"{name:24s} {rinla.split('/')[-1]}:{l0}-{l1}  GSL {f}:{g0}-{g1}  tokens {len(b)}/{len(a)}  similarity {sm.ratio():.2f}")

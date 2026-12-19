"""Minimal AMPL .dat reader for the Sierra-Paradinas instances (params and sets, 1- to 3-index)."""
import re

def _num(t):
    try:
        v = float(t)
        return int(v) if v.is_integer() and re.fullmatch(r"-?\d+", t) else v
    except ValueError:
        return t

def read_dat(path):
    txt = open(path, encoding="utf-8").read()
    # split on ';' statements
    stmts = [s.strip() for s in txt.split(";")]
    P, S = {}, {}
    for st in stmts:
        if not st or st == "data":
            continue
        st = re.sub(r"^data\s*", "", st)
        m = re.match(r"(param|set)\s+(\w+)(\[[^\]]*\])?\s*:=\s*(.*)$", st, re.S)
        if not m:
            raise ValueError("cannot parse: " + st[:80])
        kind, name, idx, body = m.groups()
        toks = body.split()
        if kind == "set":
            if idx:
                S.setdefault(name, {})[idx[1:-1]] = toks
            else:
                S[name] = toks
        else:
            if not toks:
                P[name] = {}
            elif len(toks) == 1:
                P[name] = _num(toks[0])
            else:
                # figure out arity from the first record: find tokens until a numeric one
                # records are  k1 [k2 [k3]] value ; arity = number of leading non-numeric tokens
                ar = 0
                while ar < len(toks) and not re.fullmatch(r"-?[\d.]+(e-?\d+)?", toks[ar], re.I):
                    ar += 1
                # edge case: keys such as C1 start with letters so arity is right; speeds are letters too
                step = ar + 1
                d = {}
                for i in range(0, len(toks), step):
                    key = tuple(toks[i:i + ar])
                    d[key if ar > 1 else key[0]] = _num(toks[i + ar])
                P[name] = d
    return P, S

if __name__ == "__main__":
    import sys
    P, S = read_dat(sys.argv[1])
    for k, v in P.items():
        print("param", k, len(v) if isinstance(v, dict) else v)
    for k, v in S.items():
        print("set", k, len(v))

"""Batch Sudoku solver: exact cover packed into one big integer.

729 placements (cell, digit), 324 constraints (cell, row-digit,
column-digit, box-digit) as 10-bit fields (9 placement bits + guard).
One SWAR popcount gives every constraint's remaining count per wave;
count-1 constraints are forced placements, count-0 unsatisfied is a
contradiction, and branching takes the tightest constraint.  Reads
/input/<id>.in (N then N 81-digit grids), writes /output/<id>.out.
"""

import os
import sys

# Field geometry: 324 fields of 10 bits.  FO has bit 10*f set for each
# field f; the other masks repeat a per-field pattern over all fields.
FO = ((1 << 3240) - 1) // 1023
M1 = FO * 0x55    # bits 0,2,4,6 of each field
M2 = FO * 0x33    # bits 0,1,4,5 of each field
M3 = FO * 0x0F    # bits 0-3 of each field
MLOW = FO * 0xFF  # bits 0-7 of each field
M1110 = FO * 0x0E  # bits 1-3 of each field
ALL = FO * 0x3FF  # guard bit plus every placement bit in every view
CELLX = FO & ((1 << 810) - 1)  # field-start bits of the 81 cell fields

BIT = [1 << i for i in range(81)]


def _build():
    # Peer masks from row, column and box patterns.
    colstep = ((1 << 81) - 1) // 511
    boxstep = sum(1 << o for o in (0, 1, 2, 9, 10, 11, 18, 19, 20))
    rows = [0x1FF << (9 * r) for r in range(9)]
    cols = [colstep << c for c in range(9)]
    boxes = [boxstep << (27 * (b // 3) + 3 * (b % 3)) for b in range(9)]
    peer = [rows[r] | cols[c] | boxes[(r // 3) * 3 + c // 3]
            for r in range(9) for c in range(9)]
    # POS2P[bit position]: the placement whose view bit sits there.
    pos2p = [0] * 3240
    for f in range(81):
        pos2p[10 * f:10 * f + 9] = range(f * 9, f * 9 + 9)
    pairs = [(a, d) for a in range(9) for d in range(9)]
    for f, (r, d) in enumerate(pairs, 81):
        pos2p[10 * f:10 * f + 9] = range(r * 81 + d, r * 81 + d + 81, 9)
    for f, (c, d) in enumerate(pairs, 162):
        pos2p[10 * f:10 * f + 9] = range(c * 9 + d, c * 9 + d + 729, 81)
    for f, (b, d) in enumerate(pairs, 243):
        cell0 = 27 * (b // 3) + 3 * (b % 3)
        pos2p[10 * f:10 * f + 9] = [(cell0 + (k // 3) * 9 + k % 3) * 9 + d
                                    for k in range(9)]
    # CMASK[f]: every view bit of every placement covering constraint f,
    # written as the four views' regular patterns.  FO9 has bits at
    # 10*d (d = 0..8); FO90 has bits at 90*r (r = 0..8); BOXSTEP10 has
    # bits at 10*off for the nine cell offsets inside a box.
    fo9 = FO & ((1 << 90) - 1)
    fo90 = ((1 << 810) - 1) // ((1 << 90) - 1)
    boxstep10 = sum(1 << (10 * o) for o in (0, 1, 2, 9, 10, 11, 18, 19, 20))
    cmask = [0] * 324
    for i in range(81):
        r, c = i // 9, i % 9
        b = (r // 3) * 3 + c // 3
        pos = (r % 3) * 3 + c % 3
        cmask[i] = ((0x1FF << (10 * i)) | (fo9 << (10 * (81 + 9 * r) + c))
                    | (fo9 << (10 * (162 + 9 * c) + r))
                    | (fo9 << (10 * (243 + 9 * b) + pos)))
    for r in range(9):
        for d in range(9):
            m = ((fo9 << (90 * r + d)) | (0x1FF << (10 * (81 + 9 * r + d)))
                 | (fo90 << (10 * (162 + d) + r)))
            for bc in range(3):
                m |= 7 << (10 * (243 + 9 * ((r // 3) * 3 + bc) + d) + (r % 3) * 3)
            cmask[81 + r * 9 + d] = m
    for c in range(9):
        for d in range(9):
            m = ((fo90 << (10 * c + d)) | (fo90 << (10 * (81 + d) + c))
                 | (0x1FF << (10 * (162 + 9 * c + d))))
            for br in range(3):
                m |= 0x49 << (10 * (243 + 9 * (br * 3 + c // 3) + d) + c % 3)
            cmask[162 + c * 9 + d] = m
    for b in range(9):
        br = (b // 3) * 3
        bc = (b % 3) * 3
        for d in range(9):
            m = ((boxstep10 << (10 * (9 * br + bc) + d))
                 | (0x1FF << (10 * (243 + 9 * b + d))))
            for dr in range(3):
                m |= 7 << (10 * (81 + 9 * (br + dr) + d) + bc)
            for dc in range(3):
                m |= 7 << (10 * (162 + 9 * (bc + dc) + d) + br)
            cmask[243 + b * 9 + d] = m
    # SATBITS[p]: the field-start bits of p's four constraints.
    # CONFLICT[p]: p plus every placement sharing a constraint with p.
    # NCONFLICT[p]: taking p ANDs the state with this.
    _ALL = ALL
    powf = [1 << (10 * f) for f in range(324)]
    satbits = [0] * 729
    conflict = [0] * 729
    nconflict = [0] * 729
    for i in range(81):
        r, c = i // 9, i % 9
        b = (r // 3) * 3 + c // 3
        f1b = 81 + r * 9
        f2b = 162 + c * 9
        f3b = 243 + b * 9
        s0 = powf[i]
        c0 = cmask[i]
        for d in range(9):
            p = i * 9 + d
            satbits[p] = s0 | powf[f1b + d] | powf[f2b + d] | powf[f3b + d]
            cf = c0 | cmask[f1b + d] | cmask[f2b + d] | cmask[f3b + d]
            conflict[p] = cf
            nconflict[p] = _ALL ^ cf
    return peer, pos2p, satbits, conflict, nconflict


PEER, POS2P, SATBITS, CONFLICT, NCONFLICT = _build()
PCELL = [p // 9 for p in range(729)]
PDIG = [p % 9 + 1 for p in range(729)]
KFO = [k * FO for k in range(10)]

# Translate solution bytes 1..9 to ASCII digits '1'..'9'.
_tbl = bytearray(range(256))
for _d in range(1, 10):
    _tbl[_d] = 48 + _d
TABLE = bytes(_tbl)


def propagate(P, SATX, sol, F, PD):
    """Take forced placements until none remain.

    PD[d] is the mask of cells where digit d+1 is placed.  Returns
    (P, SATX, sol, F, counts) with counts from the final wave, or
    None on contradiction.  Solved iff SATX covers CELLX.
    """
    _FO = FO
    _M1 = M1
    _M2 = M2
    _M3 = M3
    _MLOW = MLOW
    _M1110 = M1110
    _CELLX = CELLX
    _POS2P = POS2P
    _NCONFLICT = NCONFLICT
    _SATBITS = SATBITS
    _BIT = BIT
    _PCELL = PCELL
    _PDIG = PDIG
    _PEER = PEER
    while True:
        if (SATX & _CELLX) == _CELLX:
            return P, SATX, sol, F, 0
        # Placement count of every field, packed in each field's low nibble.
        x = P & _MLOW
        x = x - ((x >> 1) & _M1)
        x = (x & _M2) + ((x >> 2) & _M2)
        x = (x + (x >> 4)) & _M3
        counts = x + ((P >> 8) & _FO)
        # Fields with count 0 or 1: nibble bits 1-3 all zero.
        t = counts & _M1110
        nz = ((t >> 1) | (t >> 2) | (t >> 3)) & _FO
        le1 = _FO ^ nz
        eq1 = le1 & counts
        if (le1 ^ eq1) & ~SATX:
            return None
        if not eq1:
            return P, SATX, sol, F, counts
        m = P & (eq1 * 511)
        while m:
            lsb = m & -m
            m ^= lsb
            p = _POS2P[lsb.bit_length() - 1]
            cell = _PCELL[p]
            d = _PDIG[p] - 1
            placed = sol[cell]
            if placed:
                if placed != d + 1:
                    return None
                continue
            if PD[d] & _PEER[cell]:
                return None
            P &= _NCONFLICT[p]
            SATX |= _SATBITS[p]
            sol[cell] = d + 1
            F |= _BIT[cell]
            PD[d] |= _BIT[cell]


def search(P, SATX, sol, F, PD):
    """Propagate, then branch on the tightest constraint."""
    got = propagate(P, SATX, sol, F, PD)
    if got is None:
        return None
    P, SATX, sol, F, counts = got
    if (SATX & CELLX) == CELLX:
        return sol
    _FO = FO
    _M3 = M3
    _CELLX = CELLX
    _KFO = KFO
    _PEER = PEER
    _POS2P = POS2P
    _CONFLICT = CONFLICT
    _NCONFLICT = NCONFLICT
    _SATBITS = SATBITS
    _PCELL = PCELL
    _PDIG = PDIG
    _BIT = BIT
    field = -1
    fallback = -1
    for k in range(2, 10):
        e = (counts ^ _KFO[k]) & _M3
        nz = (e | (e >> 1) | (e >> 2) | (e >> 3)) & _FO
        eqk = _FO ^ nz
        m = eqk & _CELLX
        if m:
            # cells with exactly 2 candidates, as an 81-bit mask
            e2 = (counts ^ _KFO[2]) & _M3
            nz2 = (e2 | (e2 >> 1) | (e2 >> 2) | (e2 >> 3)) & _FO
            eq2 = (_FO ^ nz2) & _CELLX
            biv = 0
            mm = eq2
            while mm:
                lsb = mm & -mm
                mm ^= lsb
                biv |= 1 << ((lsb.bit_length() - 1) // 10)
            cands = []
            best_biv = -1
            while m:
                lsb = m & -m
                m ^= lsb
                cell = (lsb.bit_length() - 1) // 10
                b = (biv & _PEER[cell]).bit_count()
                if b > best_biv:
                    best_biv = b
                    cands = [cell]
                elif b == best_biv:
                    cands.append(cell)
            if len(cands) == 1:
                field = cands[0]
            else:
                e3 = (counts ^ _KFO[3]) & _M3
                nz3 = (e3 | (e3 >> 1) | (e3 >> 2) | (e3 >> 3)) & _FO
                eq3 = (_FO ^ nz3) & _CELLX
                tri = 0
                mm = eq3
                while mm:
                    lsb = mm & -mm
                    mm ^= lsb
                    tri |= 1 << ((lsb.bit_length() - 1) // 10)
                best_key = (-1, -1)
                for cell in cands:
                    key = ((tri & _PEER[cell]).bit_count(),
                           (F & _PEER[cell]).bit_count())
                    if key > best_key:
                        best_key = key
                        field = cell
            break
        if eqk and fallback < 0:
            fallback = ((eqk & -eqk).bit_length() - 1) // 10
    if field < 0:
        field = fallback
    bits = (P >> (10 * field)) & 0x1FF
    placements = []
    base = 10 * field
    while bits:
        lsb = bits & -bits
        bits ^= lsb
        placements.append(_POS2P[base + lsb.bit_length() - 1])
    # Least constraining placement first: fewest live placements removed.
    if len(placements) == 2:
        a, b = placements
        if (P & _CONFLICT[b]).bit_count() < (P & _CONFLICT[a]).bit_count():
            placements = [b, a]
    else:
        placements.sort(key=lambda p: (P & _CONFLICT[p]).bit_count())
    for p in placements:
        sol2 = bytearray(sol)
        PD2 = PD[:]
        cell = _PCELL[p]
        sol2[cell] = _PDIG[p]
        PD2[_PDIG[p] - 1] |= _BIT[cell]
        got = search(P & _NCONFLICT[p], SATX | _SATBITS[p], sol2, F | _BIT[cell], PD2)
        if got is not None:
            return got
    return None


def solve(grid):
    """Solve one 81-byte grid; returns a bytearray of digits 1..9."""
    mask = 0
    SATX = 0
    sol = bytearray(81)
    PD = [0] * 9
    F = 0
    _CONFLICT = CONFLICT
    _SATBITS = SATBITS
    _BIT = BIT
    for i, b in enumerate(grid):
        if b != 48:
            p = i * 9 + (b - 49)
            mask |= _CONFLICT[p]
            SATX |= _SATBITS[p]
            sol[i] = b - 48
            PD[b - 49] |= _BIT[i]
            F |= _BIT[i]
    return search(ALL & ~mask, SATX, sol, F, PD)


def main():
    # The grader mounts the case at /input/<id>.in and expects /output/<id>.out;
    # its process driver passes those host directories as MAKEFUN_INPUT_DIR /
    # MAKEFUN_OUTPUT_DIR instead, so honor the env vars when present.
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    in_path = None
    out_path = None
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            in_path = in_dir + "/" + name
            out_path = out_dir + "/" + name[:-3] + ".out"
            break
    if in_path is None:
        data = sys.stdin.buffer.read()
    else:
        with open(in_path, "rb") as f:
            data = f.read()
    toks = data.split()
    if not toks:
        os._exit(1)
    n = int(toks[0])
    out = []
    for k in range(n):
        out.append(bytes(solve(toks[1 + k])).translate(TABLE))
    res = b"\n".join(out) + b"\n"
    if out_path is None:
        sys.stdout.buffer.write(res)
        sys.stdout.buffer.flush()
    else:
        fd = os.open(out_path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
        os.write(fd, res)
        os.close(fd)
    os._exit(0)


main()

import os
import sys

# Fastest maze shortest-path solver.
# Strategy per maze, chosen by size and wall density:
#   1. trivial shapes (adjacent, single row/column) answered directly;
#   2. a monotone-path check (bitmask row DP) that proves the Manhattan
#      distance is achievable on open / sparse / random-wall mazes;
#   3. a capped Dial-bucket A* that wins when the true path is only a
#      few moves longer than Manhattan (looped and random mazes);
#   4. bidirectional bitset BFS over Python integers for wide mazes,
#      aborted to cell BFS if the frontier stays narrow (corridors);
#   5. bidirectional level BFS over a wall-padded byte grid, expanding
#      the smaller frontier, for corridor / perfect / dense mazes.
# Every path is exact; the caps only decide which exact method runs.

# Byte translation tables: open cells / walls become the bit '1'.
OPEN_BITS = bytes(49 if c in (46, 83, 69) else 48 for c in range(256))
WALL_BITS = bytes(49 if c == 35 else 48 for c in range(256))


def meet(front, prev_other, d_self, d_other, w):
    # First contact between the two searches. The answer is either
    # d_self + d_other, or one less when an edge joins the current
    # frontier (level d_self - 1) to the other side's previous
    # frontier (level d_other - 1). Checking that edge set once, at
    # the end, keeps the per-cell loop free of distance arrays.
    if prev_other:
        seen = set(prev_other)
        for p in front:
            if p - 1 in seen or p + 1 in seen or p - w in seen or p + w in seen:
                return d_self + d_other - 1
    return d_self + d_other


def cell_bfs(maze, w, s, e):
    # Bidirectional level BFS. The grid is copied into a bytearray with
    # a wall row above and below and the newline column turned into
    # walls, so neighbour steps never need bounds checks and never
    # wrap. Open cells are '.' (46); visited cells are marked 1 or 2.
    rows = (len(maze) + 1) // w
    g = bytearray(b"#" * w + maze + b"\n" + b"#" * w)
    g[w - 1::w] = b"#" * (rows + 2)
    s += w
    e += w
    g[s] = 1
    g[e] = 2
    fa = [s]
    fb = [e]
    pa = []
    pb = []
    da = 0
    db = 0
    while fa and fb:
        if len(fa) <= len(fb):
            nxt = []
            ap = nxt.append
            da += 1
            for p in fa:
                q = p - 1
                v = g[q]
                if v == 46:
                    g[q] = 1
                    ap(q)
                elif v == 2:
                    return meet(fa, pb, da, db, w)
                q = p + 1
                v = g[q]
                if v == 46:
                    g[q] = 1
                    ap(q)
                elif v == 2:
                    return meet(fa, pb, da, db, w)
                q = p - w
                v = g[q]
                if v == 46:
                    g[q] = 1
                    ap(q)
                elif v == 2:
                    return meet(fa, pb, da, db, w)
                q = p + w
                v = g[q]
                if v == 46:
                    g[q] = 1
                    ap(q)
                elif v == 2:
                    return meet(fa, pb, da, db, w)
            pa, fa = fa, nxt
        else:
            nxt = []
            ap = nxt.append
            db += 1
            for p in fb:
                q = p - 1
                v = g[q]
                if v == 46:
                    g[q] = 2
                    ap(q)
                elif v == 1:
                    return meet(fb, pa, db, da, w)
                q = p + 1
                v = g[q]
                if v == 46:
                    g[q] = 2
                    ap(q)
                elif v == 1:
                    return meet(fb, pa, db, da, w)
                q = p - w
                v = g[q]
                if v == 46:
                    g[q] = 2
                    ap(q)
                elif v == 1:
                    return meet(fb, pa, db, da, w)
                q = p + w
                v = g[q]
                if v == 46:
                    g[q] = 2
                    ap(q)
                elif v == 1:
                    return meet(fb, pa, db, da, w)
            pb, fb = fb, nxt
    return -1


def bitset_bfs(maze, w, s, e, level_cap, checkpoint):
    # Bidirectional BFS where each frontier and visited set is one
    # Python integer used as a bitset over the whole maze (the newline
    # column is a zero bit, so horizontal shifts cannot wrap). The two
    # sides alternate levels; avail holds the still-unvisited open
    # cells and is maintained by xor. Returns (answer, width) where
    # answer is None when level_cap or the narrow-frontier checkpoint
    # aborts the run, and width is the mean frontier size then.
    n = len(maze)
    open_mask = int(maze.translate(OPEN_BITS), 2)
    fa = 1 << (n - 1 - s)
    fb = 1 << (n - 1 - e)
    va = fa
    vb = fb
    avail = open_mask ^ fa ^ fb
    pa = 0
    pb = 0
    da = 0
    db = 0
    while fa and fb:
        pa = fa
        raw = (fa << 1) | (fa >> 1) | (fa << w) | (fa >> w)
        da += 1
        if raw & vb:
            return (da + db - 1 if raw & pb else da + db), 0
        fa = raw & avail
        avail ^= fa
        va |= fa
        if not fa:
            break
        pb = fb
        raw = (fb << 1) | (fb >> 1) | (fb << w) | (fb >> w)
        db += 1
        if raw & va:
            return (da + db - 1 if raw & pa else da + db), 0
        fb = raw & avail
        avail ^= fb
        vb |= fb
        levels = da + db
        if levels >= level_cap:
            return None, (fa.bit_count() + fb.bit_count()) // 2
        if levels == checkpoint:
            # A wide maze's frontier grows roughly with the level; a
            # corridor's stays a handful of cells however far it runs.
            # Only the second kind is cheaper cell by cell.
            width = (fa.bit_count() + fb.bit_count()) // 2
            if width * 8 < levels:
                return None, width
    return -1, 0


def astar(maze, w, s, e, sr, sc, er, ec, manh, cap):
    # Dial-bucket A* with the Manhattan heuristic. f = g + h changes
    # by 0 for a move towards E and by 2 for a move away, so buckets
    # indexed by (f - manh) // 2 replace a heap. Returns None when
    # the expansion cap is hit, so the caller can fall back to BFS;
    # a returned -1 is a proof that E is unreachable.
    rows = (len(maze) + 1) // w
    g = bytearray(b"#" * w + maze + b"\n" + b"#" * w)
    g[w - 1::w] = b"#" * (rows + 2)
    s += w
    e += w
    sr += 1
    er += 1
    dist = [-1] * len(g)
    dist[s] = 0
    buckets = [[s]]
    bi = 0
    expansions = 0
    while bi < len(buckets):
        bucket = buckets[bi]
        if not bucket:
            bi += 1
            continue
        f = manh + 2 * bi
        while bucket:
            p = bucket.pop()
            expansions += 1
            if expansions > cap:
                return None
            r, c = divmod(p, w)
            gg = f - abs(r - er) - abs(c - ec)
            if dist[p] != gg:
                continue
            if p == e:
                return gg
            ng = gg + 1
            q = p + 1
            if g[q] != 35 and (dist[q] < 0 or dist[q] > ng):
                dist[q] = ng
                nb = bi if c < ec else bi + 1
                if nb >= len(buckets):
                    buckets.append([])
                buckets[nb].append(q)
            q = p - 1
            if g[q] != 35 and (dist[q] < 0 or dist[q] > ng):
                dist[q] = ng
                nb = bi if c > ec else bi + 1
                if nb >= len(buckets):
                    buckets.append([])
                buckets[nb].append(q)
            q = p + w
            if g[q] != 35 and (dist[q] < 0 or dist[q] > ng):
                dist[q] = ng
                nb = bi if r < er else bi + 1
                if nb >= len(buckets):
                    buckets.append([])
                buckets[nb].append(q)
            q = p - w
            if g[q] != 35 and (dist[q] < 0 or dist[q] > ng):
                dist[q] = ng
                nb = bi if r > er else bi + 1
                if nb >= len(buckets):
                    buckets.append([])
                buckets[nb].append(q)
        bi += 1
    return -1


def monotone(maze, w, cols, sr, sc, er, ec):
    # True when a path from S to E exists using only moves that reduce
    # the Manhattan distance, which proves the answer is that distance.
    # Row-by-row DP: each row's reachable set is a bitmask, extended
    # sideways through open cells by masked shift doubling.
    bits = maze.translate(OPEN_BITS)
    dr = 1 if er > sr else -1
    dc = 1 if ec > sc else -1
    reach = 1 << (cols - 1 - sc)
    r = sr
    while True:
        open_row = int(bits[r * w:r * w + cols], 2)
        x = reach & open_row
        oo = open_row
        shift = 1
        while shift < cols:
            if dc > 0:
                x |= (x >> shift) & oo
                oo &= oo >> shift
            else:
                x |= (x << shift) & oo
                oo &= oo << shift
            shift <<= 1
        if r == er:
            return bool(x >> (cols - 1 - ec) & 1)
        if not x:
            return False
        reach = x
        r += dr


def solve(maze):
    nl = maze.find(10)
    cols = nl if nl >= 0 else len(maze)
    w = cols + 1
    s = maze.find(83)
    e = maze.find(69)
    sr, sc = divmod(s, w)
    er, ec = divmod(e, w)
    manh = abs(sr - er) + abs(sc - ec)
    if manh == 1:
        return 1
    rows = (len(maze) + 1) // w
    if rows == 1 or cols == 1:
        lo, hi = (s, e) if s < e else (e, s)
        return manh if maze.find(35, lo, hi) < 0 else -1
    cells = rows * cols
    if cells < 6000:
        return cell_bfs(maze, w, s, e)
    # Exact wall density via a translated bit count, which is faster
    # than bytes.count on large mazes.
    density = int(maze.translate(WALL_BITS), 2).bit_count() / cells
    if density < 0.32 and manh >= 40 and sr != er and sc != ec:
        if monotone(maze, w, cols, sr, sc, er, ec):
            return manh
    if density > 0.44:
        return cell_bfs(maze, w, s, e)
    checkpoint = 64 if len(maze) > 200000 else 96
    if density >= 0.28 and manh >= 60:
        # Probe with bitset BFS first: a tiny component on either side
        # is proved unreachable within a few dozen levels, which a
        # one-sided A* would only learn after exploring the big side.
        ans, width = bitset_bfs(maze, w, s, e, 80, checkpoint)
        if ans is not None:
            return ans
        ans = astar(maze, w, s, e, sr, sc, er, ec, manh, 3500 + 2 * manh)
        if ans is not None:
            return ans
        if width < 10:
            return cell_bfs(maze, w, s, e)
        ans, _ = bitset_bfs(maze, w, s, e, 1 << 30, checkpoint)
        return ans if ans is not None else cell_bfs(maze, w, s, e)
    ans, _ = bitset_bfs(maze, w, s, e, 1 << 30, checkpoint)
    return ans if ans is not None else cell_bfs(maze, w, s, e)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    except (OSError, IndexError):
        # Local-check convenience only; grading always mounts /input.
        data = sys.stdin.buffer.read()
        answers = [str(solve(maze)) for maze in data.rstrip(b"\n").split(b"\n\n")]
        sys.stdout.write("\n".join(answers) + "\n")
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    answers = [str(solve(maze)) for maze in data.rstrip(b"\n").split(b"\n\n")]
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()

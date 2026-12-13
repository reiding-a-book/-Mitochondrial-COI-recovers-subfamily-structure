import sys

def records(path):
    name, seq = None, []
    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line, []
        elif name is not None:
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)

def main(src, dst, lo, hi):
    kept, dropped = [], []
    for name, seq in records(src):
        (kept if lo <= len(seq) <= hi else dropped).append((name, seq))
    with open(dst, "w", encoding="utf-8") as f:
        for name, seq in kept:
            f.write(name + "\n")
            for i in range(0, len(seq), 60):
                f.write(seq[i:i+60] + "\n")
    print(f"kept {len(kept)} ({lo}-{hi} bp)")
    for name, seq in sorted(dropped, key=lambda r: -len(r[1])):
        print(f"dropped {len(seq):>7} bp {name[1:]}")
    if kept:
        lens = sorted(len(s) for _, s in kept)
        print(f"min {lens[0]} median {lens[len(lens)//2]} max {lens[-1]} bp")

if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(1)
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))

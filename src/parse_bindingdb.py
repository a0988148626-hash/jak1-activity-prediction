"""Parse BindingDB getLigandsByUniprots JSON (possibly truncated mid-record) into CSV."""
import re
import sys
import csv

ENTRY_RE = re.compile(
    r'\{\s*"query"\s*:\s*"(?P<query>[^"]*)",\s*'
    r'"monomerid"\s*:\s*"(?P<monomerid>[^"]*)",\s*'
    r'"smile"\s*:\s*"(?P<smile>[^"]*)",\s*'
    r'"affinity_type"\s*:\s*"(?P<affinity_type>[^"]*)",\s*'
    r'"affinity"\s*:\s*"(?P<affinity>[^"]*)",\s*'
    r'"pmid"\s*:\s*"(?P<pmid>[^"]*)",\s*'
    r'"doi"\s*:\s*"(?P<doi>[^"]*)"\s*\}',
    re.DOTALL,
)


def parse_file(path):
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        content = f.read()
    return [m.groupdict() for m in ENTRY_RE.finditer(content)]


if __name__ == "__main__":
    in_paths = sys.argv[1:-1]
    out_path = sys.argv[-1]
    rows = []
    for p in in_paths:
        parsed = parse_file(p)
        print(f"{p}: {len(parsed)} complete records parsed", file=sys.stderr)
        rows.extend(parsed)
    # dedupe exact duplicate rows (same monomerid+affinity_type+affinity+doi)
    seen = set()
    unique_rows = []
    for r in rows:
        key = (r["monomerid"], r["affinity_type"], r["affinity"], r["doi"])
        if key not in seen:
            seen.add(key)
            unique_rows.append(r)
    print(f"Total parsed: {len(rows)}, unique: {len(unique_rows)}", file=sys.stderr)
    with open(out_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=["monomerid", "smile", "affinity_type", "affinity", "pmid", "doi"])
        writer.writeheader()
        for r in unique_rows:
            writer.writerow({k: r[k] for k in ["monomerid", "smile", "affinity_type", "affinity", "pmid", "doi"]})

"""Consumer of the composite's single public output."""

import csv
import gzip
import math
import sys


def count_paired(path):
    with gzip.open(path, "rt") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        count = 0
        for row in rows:
            ratios = float(row["referenceGCRatio"]), float(row["tumorGCRatio"])
            if all(math.isfinite(value) and value > 0 for value in ratios):
                count += 1
    if not count:
        raise ValueError("No window has finite, positive ratios for both samples")
    return count


if __name__ == "__main__":
    print(count_paired(sys.argv[1]))

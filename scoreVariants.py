#!/usr/bin/env python3

import argparse
from pathlib import Path
import pandas as pd
from tqdm import tqdm
from utils.variantScoring import score_small

tqdm.pandas()


def main():
    p = argparse.ArgumentParser()

    p.add_argument("input", type=Path)
    p.add_argument("output", type=Path)

    args = p.parse_args()

    df = pd.read_csv(args.input, low_memory=False)

    df = score_small(df).sort_values(
        "normalized_final_score",
        ascending=False
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)

    df.to_csv(
        args.output,
        index=False,
        compression="infer"
    )

    print(f"Scored {len(df):,} variants: {args.output}")


if __name__ == "__main__":
    main()

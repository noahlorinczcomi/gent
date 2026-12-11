#!/usr/bin/env python3
"""Download and extract gent LD reference matrices from Zenodo."""

import argparse
import os
import tarfile
import time
import urllib.error
import urllib.request
import zipfile

RETRIES = 5
CHUNK = 1 << 20  # 1 MiB

# EUR/EAS/SAS/AMR are true zip archives; AFR parts are gzip-compressed tarballs
# despite the .zip extension, so they require tar extraction.
URLS = {
    "EUR": [("zip", "https://zenodo.org/records/16762678/files/EUR.zip")],
    "EAS": [("zip", "https://zenodo.org/records/16782543/files/EAS.zip")],
    "SAS": [("zip", "https://zenodo.org/records/16755767/files/SAS.zip")],
    "AMR": [("zip", "https://zenodo.org/records/16782541/files/AMR.zip")],
    "AFR": [
        ("tar", "https://zenodo.org/records/16780125/files/AFR_chr1-10.zip"),
        ("tar", "https://zenodo.org/records/16782180/files/AFR_chr11-22.zip"),
    ],
}


def _progress(downloaded, total_size):
    if total_size > 0:
        pct = min(100.0, downloaded * 100 / total_size)
        print(f"\r  {pct:5.1f}%  {downloaded/1e6:.1f} / {total_size/1e6:.1f} MB", end="", flush=True)
    else:
        print(f"\r  {downloaded/1e6:.1f} MB", end="", flush=True)


def download(url, dest_path):
    """Download url to dest_path, resuming a partial file and retrying on network errors."""
    part_path = dest_path + ".part"
    for attempt in range(1, RETRIES + 1):
        have = os.path.getsize(part_path) if os.path.exists(part_path) else 0
        req = urllib.request.Request(url, headers={"Range": f"bytes={have}-"} if have else {})
        try:
            with urllib.request.urlopen(req) as resp:
                if have and resp.status != 206:
                    have = 0  # server ignored the Range header: start over
                length = resp.headers.get("Content-Length")
                total = have + int(length) if length else 0
                with open(part_path, "ab" if have else "wb") as out:
                    done = have
                    while True:
                        chunk = resp.read(CHUNK)
                        if not chunk:
                            break
                        out.write(chunk)
                        done += len(chunk)
                        _progress(done, total)
            print()
            if total and os.path.getsize(part_path) < total:
                raise urllib.error.URLError("connection closed before download finished")
            os.replace(part_path, dest_path)
            return
        except urllib.error.HTTPError as e:
            if e.code == 416 and have:  # range not satisfiable: the .part file is already complete
                os.replace(part_path, dest_path)
                return
            if attempt == RETRIES or e.code < 500:
                raise
            print(f"\n  HTTP {e.code}; retrying ({attempt}/{RETRIES}) ...")
        except (urllib.error.URLError, ConnectionError, TimeoutError) as e:
            if attempt == RETRIES:
                raise
            print(f"\n  {e}; resuming ({attempt}/{RETRIES}) ...")
        time.sleep(2 ** attempt)


def fetch(fmt, url, dest_dir):
    filename = os.path.basename(url)
    dest_path = os.path.join(dest_dir, filename)

    print(f"Downloading {filename} ...")
    download(url, dest_path)

    print(f"Extracting {filename} ...")
    if fmt == "tar":
        with tarfile.open(dest_path, "r:gz") as tf:
            # The "data" filter refuses absolute paths, "..", links outside dest_dir
            # and special files. Older Pythons without it fall back to the default.
            if hasattr(tarfile, "data_filter"):
                tf.extractall(dest_dir, filter="data")
            else:
                tf.extractall(dest_dir)
    else:
        with zipfile.ZipFile(dest_path, "r") as zf:
            zf.extractall(dest_dir)
    os.remove(dest_path)
    print(f"Done: {filename}\n")


def main():
    parser = argparse.ArgumentParser(
        description="Download gent LD reference matrices from Zenodo.",
        usage="pixi run fetch-ld <population> [output_dir]",
    )
    parser.add_argument(
        "population",
        metavar="population",
        help="Population to download: EUR, EAS, SAS, AMR, AFR, or ALL (case-insensitive)",
    )
    parser.add_argument(
        "output_dir",
        nargs="?",
        default=".",
        help="Directory in which to place the extracted LD matrices (default: current directory)",
    )
    args = parser.parse_args()

    pop = args.population.upper()
    valid = set(URLS) | {"ALL"}
    if pop not in valid:
        parser.error(f"Invalid population '{args.population}'. Choose from: {', '.join(sorted(valid))}.")

    dest = args.output_dir
    os.makedirs(dest, exist_ok=True)

    targets = list(URLS) if pop == "ALL" else [pop]
    for target in targets:
        for fmt, url in URLS[target]:
            fetch(fmt, url, dest)

    print("All downloads complete.")


if __name__ == "__main__":
    main()

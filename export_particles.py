#!/usr/bin/env python3
"""
CryoSPARC Particle Image Exporter
-----------------------------------
Reads per-class .cs files, samples random particles from the referenced
.mrcs stacks, and writes a particles.json file for the CryoSPARC Particle
Overlap Analyzer (cryosparc_overlap.html).

Author:       Radhika Khera, UC Berkeley
Contact:      rakhera@berkeley.edu
Repository:   https://github.com/[your-username]/cryosparc-tools

Requirements:
    pip install numpy pillow

Usage:
    python export_particles.py \
        --job-a  J12_particles_class_00_alignments3D.cs \
                 J12_particles_class_01_alignments3D.cs \
        --job-b  J18_particles_class_00_alignments3D.cs \
                 J18_particles_class_01_alignments3D.cs \
        --names-a "Class 00" "Class 01" \
        --names-b "Class 00" "Class 01" \
        --n 100 \
        --out particles.json

Arguments:
    --job-a      .cs files for Job A classes (space-separated)
    --job-b      .cs files for Job B classes (space-separated)
    --names-a    Class names for Job A (optional, inferred from filename if omitted)
    --names-b    Class names for Job B (optional, inferred from filename if omitted)
    --n          Number of particles to sample per class (default: 100)
    --lowpass    Lowpass filter radius as fraction of Nyquist, 0-1 (default: 0 = off)
    --size       Thumbnail pixel size in the output JSON (default: 128)
    --out        Output JSON file path (default: particles.json)
"""

import argparse
import base64
import io
import json
import os
import random
import sys

import numpy as np


# ── Helpers ───────────────────────────────────────────────────────────────────

def parse_cs(path):
    """Load a cryoSPARC .cs file as a structured numpy array."""
    return np.load(path)


def resolve_mrcs_path(cs_entry, cs_file_dir):
    """
    Resolve the absolute path to the .mrcs stack referenced by a particle entry.
    cryoSPARC stores the path in the 'blob/path' field, which may be absolute
    or relative to the project directory.
    """
    raw = cs_entry["blob/path"]
    if isinstance(raw, bytes):
        raw = raw.decode("utf-8")
    raw = raw.strip()

    # Try as-is (absolute path)
    if os.path.isabs(raw) and os.path.exists(raw):
        return raw

    # Try relative to the .cs file's directory
    candidate = os.path.join(cs_file_dir, raw)
    if os.path.exists(candidate):
        return candidate

    # Try relative to current working directory
    if os.path.exists(raw):
        return raw

    # Return best guess — will produce a clear error on open
    return candidate


def read_mrcs_particle(mrcs_path, idx):
    """
    Extract a single particle image from an .mrcs stack.

    MRC/MRCS binary layout:
        Bytes 0–3:   NX  (int32) — image width in pixels
        Bytes 4–7:   NY  (int32) — image height in pixels
        Bytes 8–11:  NZ  (int32) — number of images in stack
        Bytes 12–1023: remaining header fields (ignored here)
        Bytes 1024+: image data as NZ × NY × NX float32 values
    """
    with open(mrcs_path, "rb") as f:
        header = f.read(1024)
        nx = int(np.frombuffer(header[0:4],  dtype=np.int32)[0])
        ny = int(np.frombuffer(header[4:8],  dtype=np.int32)[0])

        frame_bytes = nx * ny * 4          # float32 = 4 bytes per pixel
        offset      = 1024 + idx * frame_bytes
        f.seek(offset)
        raw  = f.read(frame_bytes)
        data = np.frombuffer(raw, dtype=np.float32).reshape(ny, nx).copy()

    return data


def normalize_image(img):
    """
    Normalize a 2D float32 image to uint8 [0, 255] using a 2–98 percentile
    contrast stretch.  Clipping outliers prevents bright/dark specks from
    collapsing the dynamic range.
    """
    low, high = np.percentile(img, [2, 98])
    if high - low < 1e-6:
        return np.zeros(img.shape, dtype=np.uint8)
    img = np.clip((img - low) / (high - low) * 255.0, 0, 255)
    return img.astype(np.uint8)


def lowpass_filter(img, radius):
    """
    Apply a circular lowpass filter in Fourier space.

    Parameters
    ----------
    img    : 2D float32 numpy array
    radius : float, fraction of Nyquist (0 = no filtering, 1 = pass everything)
    """
    if radius <= 0 or radius >= 1:
        return img
    F  = np.fft.fftshift(np.fft.fft2(img))
    ny, nx = img.shape
    Y, X   = np.ogrid[-ny // 2 : ny // 2, -nx // 2 : nx // 2]
    dist   = np.sqrt(X**2 + Y**2) / (min(nx, ny) / 2.0)
    F     *= dist <= radius
    return np.real(np.fft.ifft2(np.fft.ifftshift(F)))


def image_to_base64_png(arr, size=128):
    """
    Convert a 2D uint8 array to a base64-encoded PNG string suitable for
    embedding in JSON / HTML <img src="data:image/png;base64,..."> tags.
    """
    from PIL import Image
    pil = Image.fromarray(arr).convert("L")
    pil = pil.resize((size, size), Image.LANCZOS)
    buf = io.BytesIO()
    pil.save(buf, format="PNG", optimize=True)
    return base64.b64encode(buf.getvalue()).decode("ascii")


def infer_class_name(filename):
    """
    Infer a human-readable class name from a cryoSPARC output filename.
    e.g. 'J12_particles_class_00_alignments3D.cs' → 'Class 00'
    """
    stem  = os.path.basename(filename).replace(".cs", "")
    match = __import__("re").search(r"class[_\s]*(\d+)", stem, __import__("re").IGNORECASE)
    return "Class " + match.group(1) if match else stem


# ── Core processing ───────────────────────────────────────────────────────────

def process_class_file(cs_path, n_sample, lowpass_radius, thumb_size):
    """
    Sample n_sample particles from a per-class .cs file and extract their
    images from the referenced .mrcs stacks.

    Returns
    -------
    dict with keys:
        uids   : list of UID strings (all particles in the class)
        images : list of {uid, b64} dicts (sampled subset)
        n      : total particle count
    """
    print(f"  Reading {os.path.basename(cs_path)} ...", flush=True)

    try:
        data = parse_cs(cs_path)
    except Exception as ex:
        sys.exit(f"ERROR: Could not read {cs_path}\n  {ex}")

    n_total = len(data)
    print(f"    {n_total:,} particles found", flush=True)

    # All UIDs (for overlap computation in the browser)
    uids = [str(int(u)) for u in data["uid"]]

    # Random sample for image extraction
    sample_indices = random.sample(range(n_total), min(n_sample, n_total))
    cs_dir         = os.path.dirname(os.path.abspath(cs_path))
    images         = []

    for ii, si in enumerate(sample_indices):
        entry = data[si]
        uid   = str(int(entry["uid"]))
        try:
            mpath = resolve_mrcs_path(entry, cs_dir)
            pidx  = int(entry["blob/idx"])
            img   = read_mrcs_particle(mpath, pidx)

            if lowpass_radius > 0:
                img = lowpass_filter(img, lowpass_radius)

            img_u8 = normalize_image(img)
            b64    = image_to_base64_png(img_u8, size=thumb_size)
            images.append({"uid": uid, "b64": b64})

        except Exception as ex:
            # Record the failure but continue — missing images show as blank
            images.append({"uid": uid, "b64": None, "error": str(ex)})

        if (ii + 1) % 25 == 0 or (ii + 1) == len(sample_indices):
            print(f"    {ii + 1}/{len(sample_indices)} images extracted", flush=True)

    return {"uids": uids, "images": images, "n": n_total}


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--job-a",   nargs="+", required=True, metavar="CS",
                        help=".cs files for Job A classes")
    parser.add_argument("--job-b",   nargs="+", required=True, metavar="CS",
                        help=".cs files for Job B classes")
    parser.add_argument("--names-a", nargs="+", metavar="NAME",
                        help="Class names for Job A (inferred from filename if omitted)")
    parser.add_argument("--names-b", nargs="+", metavar="NAME",
                        help="Class names for Job B (inferred from filename if omitted)")
    parser.add_argument("--n",       type=int,   default=100,
                        help="Particles to sample per class (default: 100)")
    parser.add_argument("--lowpass", type=float, default=0.0,
                        help="Lowpass filter radius 0–1, fraction of Nyquist (default: 0 = off)")
    parser.add_argument("--size",    type=int,   default=128,
                        help="Thumbnail pixel size (default: 128)")
    parser.add_argument("--out",     default="particles.json",
                        help="Output JSON path (default: particles.json)")
    args = parser.parse_args()

    # Check Pillow is available
    try:
        from PIL import Image  # noqa: F401
    except ImportError:
        sys.exit("ERROR: Pillow is not installed.\nRun:  pip install pillow")

    all_classes = []

    for job_label, cs_files, names in [
        ("a", args.job_a, args.names_a or []),
        ("b", args.job_b, args.names_b or []),
    ]:
        for i, cs_path in enumerate(cs_files):
            # Use provided name, or infer from filename
            name = names[i] if i < len(names) else infer_class_name(cs_path)

            print(f"\n[Job {job_label.upper()}] {name}", flush=True)
            result = process_class_file(cs_path, args.n, args.lowpass, args.size)

            all_classes.append({
                "job":     job_label,
                "name":    name,
                "n_total": result["n"],
                "uids":    result["uids"],
                "images":  result["images"],
            })

    # Compute pairwise overlaps between Job A and Job B classes
    job_a_classes = [c for c in all_classes if c["job"] == "a"]
    job_b_classes = [c for c in all_classes if c["job"] == "b"]

    print("\nComputing pairwise overlaps ...", flush=True)
    overlaps = []
    for ca in job_a_classes:
        set_a = set(ca["uids"])
        for cb in job_b_classes:
            set_b    = set(cb["uids"])
            shared   = set_a & set_b
            n_shared = len(shared)
            smaller  = max(1, min(len(set_a), len(set_b)))
            overlaps.append({
                "a":            ca["name"],
                "b":            cb["name"],
                "shared_uids":  list(shared),
                "n_shared":     n_shared,
                "pct_of_smaller": round(n_shared / smaller * 100, 2),
            })
            print(f"  {ca['name']} vs {cb['name']}: "
                  f"{n_shared:,} shared ({n_shared/smaller*100:.1f}%)", flush=True)

    # Remove uid lists from classes before writing (kept only for overlap above)
    for c in all_classes:
        del c["uids"]

    output = {
        "version":   1,
        "n_sampled": args.n,
        "classes":   all_classes,
        "overlaps":  overlaps,
    }

    with open(args.out, "w") as f:
        json.dump(output, f, separators=(",", ":"))

    size_mb = os.path.getsize(args.out) / 1e6
    print(f"\n✓  Written to {args.out}  ({size_mb:.1f} MB)")
    print(f"   Load this file into the Particle viewer tab in cryosparc_overlap.html")


if __name__ == "__main__":
    main()

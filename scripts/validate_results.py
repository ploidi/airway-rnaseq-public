"""Validate exported RNA-seq tables and write a portable summary JSON."""
from __future__ import annotations
import argparse
import csv
import json
import math
import hashlib
import struct
import zlib
from pathlib import Path

def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))

def validate_png(path: Path):
    """Check PNG framing, chunk lengths/CRC, nonempty IDAT and terminal IEND."""
    data = path.read_bytes()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError(f"Missing or invalid PNG: {path.name}")
    pos, first, image_data, ended = 8, True, False, False
    while pos + 12 <= len(data):
        length = struct.unpack_from(">I", data, pos)[0]
        end = pos + 12 + length
        if end > len(data):
            break
        code, payload = data[pos+4:pos+8], data[pos+8:pos+8+length]
        crc = struct.unpack_from(">I", data, end-4)[0]
        if zlib.crc32(code + payload) != crc:
            break
        if first:
            if code != b"IHDR" or length != 13:
                break
            width, height = struct.unpack_from(">II", payload)
            if not width or not height:
                break
            first = False
        if code == b"IDAT" and length:
            image_data = True
        if code == b"IEND":
            ended = length == 0 and end == len(data)
            break
        pos = end
    if first or not image_data or not ended:
        raise ValueError(f"Missing or invalid PNG: {path.name}")

def write_manifest(directory: Path):
    names = ("analysis_summary.csv", "sample_qc.csv", "pca_coordinates.csv",
             "differential_expression.csv", "pca.png", "ma.png", "volcano.png",
             "heatmap.png", "session_info.txt", "summary.json")
    manifest = {"schema_version": 1, "files": {
        name: {"sha256": hashlib.sha256((directory / name).read_bytes()).hexdigest(),
               "bytes": (directory / name).stat().st_size} for name in names}}
    (directory / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

def validate(directory: Path) -> dict:
    directory = Path(directory)
    summaries = read_csv(directory / "analysis_summary.csv")
    if len(summaries) != 1:
        raise ValueError("Expected exactly one analysis summary")
    s = summaries[0]
    if s["dataset"] != "GSE52778" or s["design"] != "~ cell + dex" or s["contrast"] != "trt_vs_untrt":
        raise ValueError("Unexpected dataset, design, or contrast")
    qc = read_csv(directory / "sample_qc.csv")
    pca = read_csv(directory / "pca_coordinates.csv")
    de = read_csv(directory / "differential_expression.csv")
    ids = {row["sample_id"] for row in qc}
    if len(qc) != 8 or len(ids) != 8 or not all(ids) or int(s["samples"]) != 8:
        raise ValueError("Expected eight distinct samples")
    cells = {row["cell"] for row in qc}
    if len(cells) != 4 or not all(cells) or any(
        sorted(r["condition"] for r in qc if r["cell"] == cell) != ["trt", "untrt"]
        for cell in cells
    ):
        raise ValueError("Expected four matched cell lines")
    if any(not math.isfinite(float(r["size_factor"])) or float(r["size_factor"]) <= 0 or int(r["library_size"]) <= 0 or not 0 < int(r["detected_genes"]) <= min(int(r["library_size"]), int(s["genes_input"])) for r in qc):
        raise ValueError("Invalid sample QC")
    if len(pca) != 8 or {r["sample_id"]: (r["cell"], r["condition"]) for r in pca} != {r["sample_id"]: (r["cell"], r["condition"]) for r in qc}:
        raise ValueError("PCA sample annotations do not match QC")
    if any(not math.isfinite(float(r[k])) for r in pca for k in ("PC1", "PC2")):
        raise ValueError("Invalid PCA coordinates")
    if len(de) != int(s["genes_retained"]) or len({r["gene_id"] for r in de}) != len(de) or not all(r["gene_id"].strip() for r in de):
        raise ValueError("Gene count or identifiers are inconsistent")
    if int(s["genes_input"]) < len(de) or not de:
        raise ValueError("Invalid input or retained gene count")
    adjusted = up = down = 0
    fdr = float(s["fdr_threshold"])
    lfc = float(s["abs_lfc_threshold"])
    if fdr != 0.05 or lfc != 1:
        raise ValueError("Unexpected analysis thresholds")
    for r in de:
        padj = None if r["padj"] in ("NA", "") else float(r["padj"])
        fold = None if r["log2FoldChange"] in ("NA", "") else float(r["log2FoldChange"])
        if padj is not None and (not math.isfinite(padj) or not 0 <= padj <= 1):
            raise ValueError("Invalid adjusted p-value")
        if fold is not None and not math.isfinite(fold):
            raise ValueError("Invalid fold change")
        p = None if r["pvalue"] in ("NA", "") else float(r["pvalue"])
        base = float(r["baseMean"])
        se = None if r["lfcSE"] in ("NA", "") else float(r["lfcSE"])
        stat = None if r["stat"] in ("NA", "") else float(r["stat"])
        if not math.isfinite(base) or base < 0 or (se is not None and (not math.isfinite(se) or se < 0)) or (stat is not None and not math.isfinite(stat)):
            raise ValueError("Invalid DESeq2 numeric field")
        if p is not None and (not math.isfinite(p) or not 0 <= p <= 1):
            raise ValueError("Invalid raw p-value")
        if padj is not None:
            if p is None or padj + 1e-12 < p or fold is None:
                raise ValueError("Inconsistent adjusted p-value")
            adjusted += 1
        hit = padj is not None and fold is not None and padj < fdr and abs(fold) >= lfc
        if r["hit"] not in ("TRUE", "FALSE") or (r["hit"] == "TRUE") != hit:
            raise ValueError("Hit flag does not match thresholds")
        if hit and fold > 0:
            up += 1
        if hit and fold < 0:
            down += 1
    if (adjusted, up, down) != tuple(int(s[k]) for k in ("genes_adjusted", "hits_up", "hits_down")):
        raise ValueError("Summary hit counts do not match gene-level results")
    for name in ("pca.png", "ma.png", "volcano.png", "heatmap.png"):
        validate_png(directory / name)
    if not (directory / "session_info.txt").read_text(encoding="utf-8").strip():
        raise ValueError("Missing version provenance")
    return {"schema_version": 1, "dataset": s["dataset"], "design": s["design"],
            "contrast": s["contrast"], "samples": len(qc), "genes_input": int(s["genes_input"]),
            "genes_retained": len(de), "genes_adjusted": adjusted,
            "hits_up": up, "hits_down": down, "fdr_threshold": fdr,
            "abs_lfc_threshold": lfc, "scope": "count-level exploratory analysis"}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    summary = validate(args.directory)
    (args.directory / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    write_manifest(args.directory)
    print(json.dumps(summary, indent=2))

if __name__ == "__main__":
    main()

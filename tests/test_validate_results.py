import csv
import struct
import zlib
import json
import hashlib
import tempfile
import unittest
from pathlib import Path
from scripts.validate_results import validate, write_manifest

def png_fixture():
    def chunk(kind, data):
        return struct.pack(">I", len(data)) + kind + data + struct.pack(">I", zlib.crc32(kind + data))
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB",1,1,8,0,0,0,0))
            + chunk(b"IDAT", zlib.compress(b"\x00\x00")) + chunk(b"IEND", b""))

def write(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(fields)
        w.writerows(rows)

class ContractTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.d = Path(self.tmp.name)
        q = [[f"S{i}{j}", f"C{i}", c, 100, 4, 1.0] for i in range(4) for j,c in enumerate(("untrt","trt"))]
        write(self.d/"sample_qc.csv", ["sample_id","cell","condition","library_size","detected_genes","size_factor"], q)
        write(self.d/"pca_coordinates.csv", ["sample_id","cell","condition","PC1","PC2"], [r[:3]+[0.1,0.2] for r in q])
        write(self.d/"differential_expression.csv", ["gene_id","padj","log2FoldChange","hit","baseMean","lfcSE","stat","pvalue"], [["g1",.01,2,"TRUE",20,.4,5,.001],["g2",.02,-1,"TRUE",15,.3,-3,.005],["g3","NA",0,"FALSE",2,.5,0,.9],["g4",.1,2,"FALSE",20,.9,2,.05]])
        write(self.d/"analysis_summary.csv", ["dataset","samples","genes_input","genes_retained","genes_adjusted","hits_up","hits_down","fdr_threshold","abs_lfc_threshold","design","contrast"], [["GSE52778",8,5,4,3,1,1,.05,1,"~ cell + dex","trt_vs_untrt"]])
        for name in ("pca.png","ma.png","volcano.png","heatmap.png"):
            (self.d/name).write_bytes(png_fixture()) # synthetic 1x1 PNG, never biological data
        (self.d/"session_info.txt").write_text("synthetic fixture (not RNA-seq results)", encoding="utf-8")

    def test_valid_summary(self):
        s = validate(self.d)
        self.assertEqual((s["samples"],s["hits_up"],s["hits_down"]),(8,1,1))

    def test_wrong_hit_flag(self):
        p = self.d/"differential_expression.csv"
        p.write_text(p.read_text().replace("g1,0.01,2,TRUE","g1,0.01,2,FALSE"))
        with self.assertRaisesRegex(ValueError,"Hit flag"):
            validate(self.d)

    def test_bad_pairing(self):
        p = self.d/"sample_qc.csv"
        p.write_text(p.read_text().replace("S00,C0,untrt","S00,C0,trt"))
        with self.assertRaisesRegex(ValueError,"matched cell lines"):
            validate(self.d)

    def test_missing_plot(self):
        (self.d/"ma.png").write_bytes(b"invalid")
        with self.assertRaisesRegex(ValueError,"invalid PNG"):
            validate(self.d)

    def test_truncated_png(self):
        (self.d/"pca.png").write_bytes(png_fixture()[:-5])
        with self.assertRaisesRegex(ValueError,"invalid PNG"):
            validate(self.d)

    def test_inconsistent_pvalue(self):
        p = self.d/"differential_expression.csv"
        p.write_text(p.read_text().replace(",5,0.001",",5,0.9"))
        with self.assertRaisesRegex(ValueError,"adjusted p-value"):
            validate(self.d)

    def test_manifest_hash(self):
        summary = validate(self.d)
        (self.d/"summary.json").write_text(json.dumps(summary), encoding="utf-8")
        write_manifest(self.d)
        manifest = json.loads((self.d/"manifest.json").read_text())
        self.assertEqual(manifest["files"]["pca.png"]["sha256"], hashlib.sha256(png_fixture()).hexdigest())
        self.assertEqual(len(manifest["files"]),10)

    def test_bad_summary_counts(self):
        p = self.d/"analysis_summary.csv"
        p.write_text(p.read_text().replace("8,5,4,3,1,1","8,5,4,3,2,1"))
        with self.assertRaisesRegex(ValueError,"hit counts"):
            validate(self.d)

if __name__ == "__main__":
    unittest.main()

#!/usr/bin/env python3
"""Test data for SeqVerdict: only public variants (tumor hotspots and known polymorphisms), no
patient data. QUAL/FORMAT/sample are invented and only there for testing.

  python make_testdata.py create   -> out/testdata/test{10,20}_{hg38,hg19}.vcf,
                                    test20_hg38.vcf.gz, test10_no_genome.vcf (needs genome/hg38.2bit + hg19.2bit;
                                    aborts if a REF does not match the genome)
  python make_testdata.py ensembl    -> checks each variant via Ensembl VEP REST (GRCh38 and GRCh37): gene, protein
                                    change (canonical transcript) and rsID; saves the answers as JSON and
                                    writes ENSEMBL-CHECK.md
  python make_testdata.py comparison -> are the prompts (±500) from test20_hg38 and test20_hg19 character-identical?
                                    result: out/testdata/PROMPT-COMPARISON-hg19-hg38.txt
"""
from __future__ import annotations

import gzip
import json
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import seqverdict_core as K  # noqa: E402

BASE_DIR = HERE.parent
TARGET = BASE_DIR / "out" / "testdata"
GENOMES = BASE_DIR / "genome"

# name, rsID, expected per ALT, hg38 (chrom, pos, ref, alt), hg19 (chrom without chr, pos, ref, alt), expected HGVSp
# REF "?" = from the genome (special lines). The first 10 entries form test10, all 20 test20.
VARIANTS = [
    ("KRAS_p.G12D,KRAS_p.G12V", ".", "pathogen,pathogen", ("chr12", 25245350, "C", "T,A"), ("12", 25398284, "C", "T,A"),
     "p.Gly12Asp,p.Gly12Val"),
    ("BRAF_p.V600E", ".", "pathogen", ("chr7", 140753336, "A", "T"), ("7", 140453136, "A", "T"), "p.Val600Glu"),
    ("TP53_p.R175H", ".", "pathogen", ("chr17", 7675088, "C", "T"), ("17", 7578406, "C", "T"), "p.Arg175His"),
    ("PIK3CA_p.H1047R", ".", "pathogen", ("chr3", 179234297, "A", "G"), ("3", 178952085, "A", "G"), "p.His1047Arg"),
    ("EGFR_p.L858R", ".", "pathogen", ("chr7", 55191822, "T", "G"), ("7", 55259515, "T", "G"), "p.Leu858Arg"),
    ("TP53_p.P72R", "rs1042522", "benign", ("chr17", 7676154, "G", "C"), ("17", 7579472, "G", "C"), "p.Pro72Arg"),
    ("EGFR_p.Q787Q", "rs1050171", "benign", ("chr7", 55181370, "G", "A"), ("7", 55249063, "G", "A"), "p.Gln787="),
    ("EGFR_p.E746_A750del", ".", "pathogen", ("chr7", 55174771, "AGGAATTAAGAGAAGC", "A"),
     ("7", 55242464, "AGGAATTAAGAGAAGC", "A"), "p.Glu746_Ala750del"),
    ("TP53_Referenzruf", ".", ".", ("chr17", 7674220, "?", "."), ("17", 7577538, "?", "."), ""),
    ("CDKN2A_Deletion", ".", ".", ("chr9", 21967751, "?", "<DEL>"), ("9", 21967750, "?", "<DEL>"), ""),
    ("IDH1_p.R132H", ".", "pathogen", ("chr2", 208248388, "C", "T"), ("2", 209113112, "C", "T"), "p.Arg132His"),
    ("NRAS_p.Q61K", ".", "pathogen", ("chr1", 114713909, "G", "T"), ("1", 115256530, "G", "T"), "p.Gln61Lys"),
    ("PIK3CA_p.E545K", ".", "pathogen", ("chr3", 179218303, "G", "A"), ("3", 178936091, "G", "A"), "p.Glu545Lys"),
    ("TP53_p.R273H", ".", "pathogen", ("chr17", 7673802, "C", "T"), ("17", 7577120, "C", "T"), "p.Arg273His"),
    ("JAK2_p.V617F", ".", "pathogen", ("chr9", 5073770, "G", "T"), ("9", 5073770, "G", "T"), "p.Val617Phe"),
    ("EGFR_p.T790M", ".", "pathogen", ("chr7", 55181378, "C", "T"), ("7", 55249071, "C", "T"), "p.Thr790Met"),
    ("ERBB2_p.I655V", "rs1136201", "benign", ("chr17", 39723335, "A", "G"), ("17", 37879588, "A", "G"), "p.Ile655Val"),
    ("EGFR_p.R521K", "rs2227983", "benign", ("chr7", 55161562, "G", "A"), ("7", 55229255, "G", "A"), "p.Arg521Lys"),
    ("BRCA2_p.N372H", "rs144848", "benign", ("chr13", 32332592, "A", "C"), ("13", 32906729, "A", "C"), "p.Asn372His"),
    ("NPM1_p.W288Cfs*12", ".", "pathogen", ("chr5", 171410539, "C", "CTCTG"), ("5", 170837543, "C", "CTCTG"),
     "p.Trp288CysfsTer12"),
]
CDKN2A_END = {"hg38": 21995301, "hg19": 21995300}


def lines(assembly: str, n: int):
    """VCF data lines (text) for the first n variants; REF is checked against the genome."""
    out_dir = []
    with K.TwoBit(GENOMES / f"{assembly}.2bit") as zb:
        for name, rs, ext, v38, v19, _ in VARIANTS[:n]:
            chrom, pos, ref, alt = v38 if assembly == "hg38" else v19
            g = K.genome_name(chrom, zb)
            if ref == "?":
                ref = zb.fetch(g, pos - 1, pos)
            real = zb.fetch(g, pos - 1, pos - 1 + len(ref))
            if real != ref:
                raise SystemExit(f"REF does not match: {assembly} {name} {chrom}:{pos} VCF {ref} genome {real}")
            info = f"TEST={name};ERWARTET={ext}"
            if alt == "<DEL>":
                info = f"SVTYPE=DEL;END={CDKN2A_END[assembly]};" + info
            n_alt = len(alt.split(","))
            gt, af = ("0/0", ".") if alt == "." else (("1/2", "0.21,0.17") if n_alt == 2 else ("0/1", "0.34"))
            out_dir.append("\t".join([chrom, str(pos), rs, ref, alt, "50", "PASS", info, "GT:AF", f"{gt}:{af}"]))
    return out_dir


def header(assembly: str | None, chroms):
    z = ["##fileformat=VCFv4.2", "##fileDate=20261202",
         "##source=Carbon-X-VCF Testdaten (oeffentliche Hotspots und Polymorphismen, keine Patientendaten; "
         "QUAL/FORMAT/Probe erfunden)"]
    if assembly:
        z.append(f"##reference={'GRCh38' if assembly == 'hg38' else 'GRCh37'}")
        for c in chroms:
            z.append(f"##contig=<ID={c},length={K.LENGTHS[assembly][K._short(c)]}>")
    z += ['##INFO=<ID=TEST,Number=A,Type=String,Description="Name der Testvariante (Gen_Proteinaenderung)">',
          '##INFO=<ID=ERWARTET,Number=A,Type=String,Description="Erwartung laut Literatur: pathogen (Hotspot) oder '
          'benign (Polymorphismus); geht nicht an das Modell">',
          '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Typ der Strukturvariante">',
          '##INFO=<ID=END,Number=1,Type=Integer,Description="Endposition der Strukturvariante">',
          '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotyp">',
          '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allelfrequenz (erfunden)">',
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR_TEST"]
    return "\n".join(z) + "\n"


def create():
    TARGET.mkdir(parents=True, exist_ok=True)
    for assembly in ("hg38", "hg19"):
        for n in (10, 20):
            dz = lines(assembly, n)
            chroms = list(dict.fromkeys(z.split("\t")[0] for z in dz))
            text = header(assembly, chroms) + "".join(z + "\n" for z in dz)
            (TARGET / f"test{n}_{assembly}.vcf").write_text(text, encoding="utf-8")
            if (n, assembly) == (20, "hg38"):
                with gzip.open(TARGET / "test20_hg38.vcf.gz", "wt", encoding="utf-8") as f:
                    f.write(text)
    dz = lines("hg38", 10)
    (TARGET / "test10_no_genome.vcf").write_text(header(None, []) + "".join(z + "\n" for z in dz), encoding="utf-8")
    for p in sorted(TARGET.glob("test*")):
        print(p)


def _vep(server, variants):
    req = urllib.request.Request(f"https://{server}/vep/homo_sapiens/region",
                                 data=json.dumps({"variants": variants, "hgvs": 1, "canonical": 1}).encode(),
                                 headers={"Content-Type": "application/json", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.load(r)


def ensembl():
    TARGET.mkdir(parents=True, exist_ok=True)
    lines_md = ["# Check of the test variants via Ensembl VEP REST", "",
                 "Canonical transcript, per allele: expected against found protein change, rsID among the "
                 "colocalized variants.", "",
                 "| Genome | Variant | expected | Ensembl VEP | rsID | Result |", "|---|---|---|---|---|---|"]
    err = 0
    for assembly, server, idx in (("hg38", "remainder.ensembl.org", 3), ("hg19", "grch37.remainder.ensembl.org", 4)):
        chk = [v for v in VARIANTS if v[5]]
        variants = []
        for v in chk:
            chrom, pos, ref, alt = v[idx]
            variants.append(f"{chrom.removeprefix('chr')} {pos} {v[0]} {ref} {alt} . . .")
        answer = _vep(server, variants)
        (TARGET / f"ensembl-vep-{'GRCh38' if assembly == 'hg38' else 'GRCh37'}.json").write_text(
            json.dumps(answer, indent=1), encoding="utf-8")
        after_id = {a.get("id"): a for a in answer}
        for v in chk:
            a = after_id.get(v[0], {})
            canon = sorted((t for t in a.get("transcript_consequences", []) if t.get("canonical") == 1),
                         key=lambda t: not t.get("hgvsp"))      # protein change first (not neighboring gene)
            found = []
            for allele in v[idx][3].split(","):
                t = next((t for t in canon if t.get("variant_allele") == allele or
                          (len(v[idx][2]) != len(allele) and t.get("hgvsp"))), None)
                found.append(f"{t.get('gene_symbol')} {t.get('hgvsp', '').split(':')[-1].replace('%3D', '=')}" if t else "–")
            rs = {c.get("id") for c in a.get("colocated_variants", [])}
            ok_p = all(e in g for e, g in zip(v[5].split(","), found))
            ok_rs = v[1] == "." or v[1] in rs
            err += not (ok_p and ok_rs)
            lines_md.append(f"| {assembly} | {v[0]} | {v[5]} | {', '.join(found)} | "
                             f"{v[1] if v[1] != '.' else ''}{' ✓' if v[1] != '.' and ok_rs else ''} | "
                             f"{'OK' if ok_p and ok_rs else 'ERROR'} |")
    lines_md += ["", f"Error: {err}"]
    (TARGET / "ENSEMBL-CHECK.md").write_text("\n".join(lines_md) + "\n", encoding="utf-8")
    print("\n".join(lines_md))
    return err


def comparison():
    def prompts(vcf, assembly):
        out_dir = []
        with K.TwoBit(GENOMES / f"{assembly}.2bit") as zb:
            for no, f, h in K.records(vcf):
                for a in K.split_parts(no, f, h):
                    K.prepare(a, zb, assembly)
                    if a.scorable:
                        li, re_, _ = K.flanks(zb, a, 500)
                        out_dir.append((a.short(), K.PROMPTS["standard"].format(ref=li + a.ref + re_, alt=li + a.alt + re_)))
        return out_dir
    p38, p19 = prompts(TARGET / "test20_hg38.vcf", "hg38"), prompts(TARGET / "test20_hg19.vcf", "hg19")
    lines = [f"{len(p38)} alleles, prompts (±500) character-identical in hg38 and hg19: {sum(a[1] == b[1] for a, b in zip(p38, p19))}"]
    lines += [f"different: {a[0]}" for a, b in zip(p38, p19) if a[1] != b[1]]
    (TARGET / "PROMPT-COMPARISON-hg19-hg38.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    command = sys.argv[1] if len(sys.argv) > 1 else ""
    if command == "create":
        create()
    elif command == "comparison":
        comparison()
    elif command == "ensembl":
        sys.exit(1 if ensembl() else 0)
    else:
        print(__doc__)
        sys.exit(2)

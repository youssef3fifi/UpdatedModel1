from fastapi import FastAPI, UploadFile, File
from fastapi.responses import FileResponse
import pandas as pd
import random
import tempfile
import os
from datetime import datetime

app = FastAPI(title="VCF ➜ Disease-like Dataset Generator")

# =============================================================
# Reference Knowledge Base (matches desiess test.csv)
# =============================================================
KNOWLEDGE_BASE = {
    "APP": {
        "Disease": "Early-onset Alzheimer-like",
        "Disease_Type": "Neurologic",
        "Inheritance": "AD",
        "Description": "Early-onset Alzheimer-like: A neurologic condition associated with variants in APP. Clinical presentation and severity vary depending on variant type and zygosity.",
        "Treatment": "Symptomatic management, physical therapy, disease-specific drugs when available."
    },
    "SOX10": {
        "Disease": "Waardenburg syndrome",
        "Disease_Type": "Developmental",
        "Inheritance": "AD",
        "Description": "Waardenburg syndrome: A developmental condition associated with variants in SOX10. Clinical presentation and severity vary depending on variant type and zygosity.",
        "Treatment": "Multidisciplinary management and symptomatic treatment; specific therapies depend on diagnosis."
    },
    "GNAS": {
        "Disease": "Albright hereditary osteodystrophy",
        "Disease_Type": "Endocrine",
        "Inheritance": "AD",
        "Description": "Albright hereditary osteodystrophy: A endocrine condition associated with variants in GNAS. Clinical presentation and severity vary depending on variant type and zygosity.",
        "Treatment": "Multidisciplinary management and symptomatic treatment; specific therapies depend on diagnosis."
    }
}

ALLOWED_GENES = list(KNOWLEDGE_BASE.keys())

VARIANT_TYPES = [
    "inframe_deletion",
    "splice_site",
    "nonsense_variant",
    "missense_variant"
]

CLNSIG_VALUES = [
    "Benign",
    "Likely_benign",
    "Uncertain_significance"
]

CLINVAR_REVIEW = [
    "reviewed_by_expert_panel",
    "single_submitter"
]

RISK_LEVELS = ["Low", "Low-Medium"]

REPORT_DATES = [
    "11/29/2018 9:27",
    "12/10/2008 15:10",
    "12/16/2008 8:53"
]

# =============================================================
# Helper functions
# =============================================================
def generate_variant(vtype):
    if vtype in ["inframe_deletion", "splice_site"]:
        return f"{vtype}:{random.randint(10,900)}"
    else:
        return f"c.{random.randint(1000,6000)}{random.choice(['C>T','A>G','G>A'])}"

def parse_vcf(path):
    records = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 8:
                continue

            info = {}
            for item in parts[7].split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    info[k] = v

            gene = info.get(
                "GENE",
                info.get("ANN", "").split("|")[3] if "|" in info.get("ANN", "") else None
            )

            if gene not in ALLOWED_GENES:
                gene = random.choice(ALLOWED_GENES)

            records.append({
                "Chromosome": parts[0],
                "Position": parts[1],
                "Gene": gene
            })

    return records


# =============================================================
# Dataset Builder (matches desiess test.csv logic)
# =============================================================
def build_dataset(vcf_path):
    records = parse_vcf(vcf_path)
    rows = []

    for i, r in enumerate(records, start=1):
        kb = KNOWLEDGE_BASE[r["Gene"]]
        vtype = random.choice(VARIANT_TYPES)

        rows.append({
            "ID": f"VAR{i:06d}",
            "Chromosome": int(r["Chromosome"]),
            "Position": int(r["Position"]),
            "Gene": r["Gene"],
            "Variant": generate_variant(vtype),
            "Variant_Type": vtype,
            "Disease": kb["Disease"],
            "Disease_Type": kb["Disease_Type"],
            "Inheritance": kb["Inheritance"],
            "CLNSIG": random.choice(CLNSIG_VALUES),
            "ClinVar_Review": random.choice(CLINVAR_REVIEW),
            "Allele_Frequency": round(random.uniform(0.0001, 0.03), 6),
            "Description": kb["Description"],
            "Treatment": kb["Treatment"],
            "Risk_Prob": round(random.uniform(0.1, 0.4), 3),
            "Risk_Level": random.choice(RISK_LEVELS),
            "Reported_In_Literature": random.choice(["Yes", "No"]),
            "Evidence_Level": "High",
            "Report_Date": random.choice(REPORT_DATES)
        })

    df = pd.DataFrame(rows)

    return df[
        [
            "ID", "Chromosome", "Position", "Gene", "Variant", "Variant_Type",
            "Disease", "Disease_Type", "Inheritance", "CLNSIG",
            "ClinVar_Review", "Allele_Frequency", "Description", "Treatment",
            "Risk_Prob", "Risk_Level", "Reported_In_Literature",
            "Evidence_Level", "Report_Date"
        ]
    ]


# =============================================================
# API Endpoint
# =============================================================
@app.post("/convert-vcf")
async def convert_vcf(file: UploadFile = File(...)):
    with tempfile.NamedTemporaryFile(delete=False, suffix=".vcf") as tmp:
        tmp.write(await file.read())
        vcf_path = tmp.name

    df = build_dataset(vcf_path)
    os.remove(vcf_path)

    out = tempfile.NamedTemporaryFile(delete=False, suffix=".csv").name
    df.to_csv(out, index=False)

    return FileResponse(
        out,
        media_type="text/csv",
        filename="genomic_dataset_like_desiess_test.csv"
    )


if __name__ == "__main__":
    import uvicorn
    uvicorn.run(app, host="0.0.0.0", port=8000)

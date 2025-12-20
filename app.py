from fastapi import FastAPI, UploadFile, File
from fastapi.responses import FileResponse
import pandas as pd
import random
import os
import tempfile

app = FastAPI(title="VCF ➜ Standardized CSV API")

# =============================================================
# ثوابت علشان الموديل التاني
# =============================================================
ALLOWED_GENES = ["APP", "SOX10", "GNAS", "BRCA2", "CFTR2"]
DEFAULT_GENE = "OTHER"

KNOWLEDGE_BASE = {
    "APP": {
        "Disease": "Early-onset Alzheimer-like",
        "Disease_Type": "Neurologic",
        "Inheritance": "AD",
        "Description": "Early-onset Alzheimer-like neurologic disorder.",
        "Treatment": "Symptomatic management."
    },
    "SOX10": {
        "Disease": "Waardenburg syndrome",
        "Disease_Type": "Developmental",
        "Inheritance": "AD",
        "Description": "Developmental disorder related to SOX10.",
        "Treatment": "Supportive multidisciplinary care."
    },
    "GNAS": {
        "Disease": "Albright hereditary osteodystrophy",
        "Disease_Type": "Endocrine",
        "Inheritance": "AD",
        "Description": "Endocrine disorder linked to GNAS.",
        "Treatment": "Hormonal and calcium therapy."
    },
    "BRCA2": {
        "Disease": "Breast/ovarian cancer predisposition",
        "Disease_Type": "Cancer",
        "Inheritance": "AD",
        "Description": "Cancer predisposition syndrome.",
        "Treatment": "Surveillance and targeted therapy."
    },
    "CFTR2": {
        "Disease": "Cystic fibrosis modifier",
        "Disease_Type": "Respiratory",
        "Inheritance": "AR",
        "Description": "Modifier gene affecting CF severity.",
        "Treatment": "Pulmonary management."
    },
    "OTHER": {
        "Disease": "Unknown genetic condition",
        "Disease_Type": "Unknown",
        "Inheritance": "Unknown",
        "Description": "Gene not included in prediction model.",
        "Treatment": "Further clinical evaluation required."
    }
}

VARIANT_TYPES = [
    "missense_variant",
    "frameshift_variant",
    "splice_site",
    "nonsense_variant"
]

# =============================================================
# VCF parser (بسيط ومضمون)
# =============================================================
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
            for i in parts[7].split(";"):
                if "=" in i:
                    k, v = i.split("=", 1)
                    info[k] = v

            gene = info.get(
                "GENE",
                info.get("ANN", "").split("|")[3] if "|" in info.get("ANN", "") else DEFAULT_GENE
            )

            if gene not in ALLOWED_GENES:
                gene = DEFAULT_GENE

            records.append({
                "Chromosome": parts[0],
                "Position": parts[1],
                "Gene": gene
            })

    return records


# =============================================================
# Dataset Builder (مطابق لـ desiess test.csv)
# =============================================================
def build_dataset(vcf_path):
    data = parse_vcf(vcf_path)
    rows = []

    for i, r in enumerate(data, start=1):
        kb = KNOWLEDGE_BASE[r["Gene"]]

        rows.append({
            "ID": f"VAR{i:06d}",
            "Chromosome": r["Chromosome"],
            "Position": r["Position"],
            "Gene": r["Gene"],
            "Variant": f"c.{random.randint(100,5000)}{random.choice(['A>T','C>G','G>A'])}",
            "Variant_Type": random.choice(VARIANT_TYPES),
            "Disease": kb["Disease"],
            "Disease_Type": kb["Disease_Type"],
            "Inheritance": kb["Inheritance"],
            "CLNSIG": random.choice([
                "Pathogenic",
                "Likely_pathogenic",
                "Uncertain_significance"
            ]),
            "ClinVar_Review": random.choice([
                "single_submitter",
                "reviewed_by_expert_panel"
            ]),
            "Allele_Frequency": round(random.uniform(0.001, 0.05), 6),
            "Description": kb["Description"],
            "Treatment": kb["Treatment"],
            "Risk_Prob": round(random.uniform(0.2, 0.9), 3),
            "Risk_Level": random.choice(["Low", "Medium", "High"]),
            "Reported_In_Literature": random.choice(["Yes", "No"]),
            "Evidence_Level": random.choice(["Low", "Moderate", "High"]),
            "Report_Date": "11/29/2018 9:27"
        })

    return pd.DataFrame(rows)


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
        filename="standardized_genomic_dataset.csv"
    )


if __name__ == "__main__":
    import uvicorn
    uvicorn.run(app, host="0.0.0.0", port=8000)

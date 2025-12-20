from fastapi import FastAPI, UploadFile, File
from fastapi.responses import FileResponse
import pandas as pd
import random
import os
import tempfile
from datetime import datetime

app = FastAPI(title="Genomic VCF ➜ CSV Dataset Generator")

# =============================================================
# Knowledge Base (Rule-Based, NOT AI)
# =============================================================
KNOWLEDGE_BASE = {
    "APP": {
        "disease": "Early-onset Alzheimer-like",
        "type": "Neurologic",
        "inh": "AD",
        "desc": "Early-onset Alzheimer-like: A neurologic condition associated with variants in APP.",
        "treat": "Symptomatic management and disease-specific drugs."
    },
    "SOX10": {
        "disease": "Waardenburg syndrome",
        "type": "Developmental",
        "inh": "AD",
        "desc": "Waardenburg syndrome: A developmental disorder linked to SOX10 variants.",
        "treat": "Multidisciplinary and supportive management."
    },
    "GNAS": {
        "disease": "Albright hereditary osteodystrophy",
        "type": "Endocrine",
        "inh": "AD",
        "desc": "Albright hereditary osteodystrophy associated with GNAS variants.",
        "treat": "Hormonal therapy and calcium regulation."
    },
    "BRCA2": {
        "disease": "Breast/ovarian cancer predisposition",
        "type": "Cancer",
        "inh": "AD",
        "desc": "Cancer predisposition syndrome related to BRCA2 variants.",
        "treat": "Surveillance, prophylactic surgery, targeted therapy."
    },
    "CFTR2": {
        "disease": "Modifier CF gene",
        "type": "Respiratory",
        "inh": "AR",
        "desc": "Pulmonary modifier gene affecting cystic fibrosis severity.",
        "treat": "Airway clearance and infection management."
    }
}

VARIANT_TYPES = [
    "missense_variant",
    "frameshift_variant",
    "splice_site",
    "nonsense_variant"
]

# =============================================================
# VCF Parsing (Minimal – used only to count & extract basics)
# =============================================================
def parse_vcf(vcf_path):
    records = []
    with open(vcf_path) as f:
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
                info.get("ANN", "").split("|")[3] if "|" in info.get("ANN", "") else "Unknown"
            )

            records.append({
                "chrom": parts[0],
                "pos": parts[1],
                "gene": gene
            })

    return records


# =============================================================
# Dataset Builder (Template-Based like old code)
# =============================================================
def build_dataset(vcf_path):
    vcf_records = parse_vcf(vcf_path)
    rows = []

    for i, rec in enumerate(vcf_records, start=1):
        gene = rec["gene"]
        kb = KNOWLEDGE_BASE.get(gene, list(KNOWLEDGE_BASE.values())[0])

        rows.append({
            "ID": f"VAR{i:06d}",
            "Chromosome": rec["chrom"],
            "Position": rec["pos"],
            "Gene": gene,
            "Variant": f"c.{random.randint(100,5000)}{random.choice(['A>T','C>G','G>A'])}",
            "Variant_Type": random.choice(VARIANT_TYPES),
            "Disease": kb["disease"],
            "Disease_Type": kb["type"],
            "Inheritance": kb["inh"],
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
            "Description": kb["desc"],
            "Treatment": kb["treat"],
            "Risk_Prob": round(random.uniform(0.2, 0.9), 3),
            "Risk_Level": random.choice(["Low", "Medium", "High"]),
            "Reported_In_Literature": random.choice(["Yes", "No"]),
            "Evidence_Level": random.choice(["Low", "Moderate", "High"]),
            "Report_Date": random.choice([
                "11/29/2018 9:27",
                "05/14/2017 14:12",
                "08/03/2016 11:05"
            ])
        })

    df = pd.DataFrame(rows)

    return df[
        [
            "ID", "Chromosome", "Position", "Gene", "Variant", "Variant_Type",
            "Disease", "Disease_Type", "Inheritance", "CLNSIG", "ClinVar_Review",
            "Allele_Frequency", "Description", "Treatment", "Risk_Prob",
            "Risk_Level", "Reported_In_Literature", "Evidence_Level", "Report_Date"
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

    output_path = tempfile.NamedTemporaryFile(delete=False, suffix=".csv").name
    df.to_csv(output_path, index=False)

    return FileResponse(
        output_path,
        media_type="text/csv",
        filename="genomic_dataset_model1.csv"
    )


if __name__ == "__main__":
    import uvicorn
    uvicorn.run(app, host="0.0.0.0", port=8000)

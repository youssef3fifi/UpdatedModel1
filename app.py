from fastapi import FastAPI, UploadFile, File
from fastapi.responses import FileResponse
import pandas as pd
from datetime import datetime
import tempfile
import os

app = FastAPI(title="Genomic VCF ➜ AI CSV API")

# ===============================
# VCF PARSER
# ===============================
def parse_vcf(vcf_path):
    rows = []
    with open(vcf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")

            info = parts[7]
            info_dict = {}
            for field in info.split(";"):
                if "=" in field:
                    k, v = field.split("=", 1)
                    info_dict[k] = v

            rows.append({
                "ID": parts[2],
                "Chromosome": parts[0],
                "Position": int(parts[1]),
                "REF": parts[3],
                "ALT": parts[4],
                "INFO": info_dict
            })
    return pd.DataFrame(rows)

# ===============================
# ANNOTATION EXTRACTORS
# ===============================
def extract_gene_variant(info):
    gene = "Unknown"
    variant_type = "unknown"

    if "ANN" in info:
        ann = info["ANN"].split(",")[0].split("|")
        if len(ann) > 3:
            variant_type = ann[1]
            gene = ann[3]

    return gene, variant_type

def extract_clnsig(info):
    return info.get("CLNSIG", "Unknown")

def extract_af(info):
    try:
        return float(info.get("AF", 0.01))
    except:
        return 0.01

# ===============================
# AI ENGINES
# ===============================
def risk_engine(variant_type, clnsig, af):
    score = 0.15
    clnsig = clnsig.lower()

    if "pathogenic" in clnsig:
        score += 0.35
    elif "likely_pathogenic" in clnsig:
        score += 0.25
    elif "benign" in clnsig:
        score -= 0.05

    if variant_type in ["frameshift_variant", "nonsense_variant"]:
        score += 0.3
    elif variant_type in ["splice_acceptor_variant", "splice_donor_variant"]:
        score += 0.25
    elif variant_type == "missense_variant":
        score += 0.15

    if af < 0.001:
        score += 0.1
    elif af > 0.05:
        score -= 0.1

    score = max(0.05, min(score, 0.95))
    level = "High" if score >= 0.7 else "Medium" if score >= 0.4 else "Low"

    return round(score, 3), level

def evidence_engine(variant_type):
    if variant_type in [
        "frameshift_variant",
        "splice_acceptor_variant",
        "splice_donor_variant",
        "nonsense_variant"
    ]:
        return "High"
    elif variant_type == "missense_variant":
        return "Moderate"
    return "Low"

def disease_engine(gene):
    if gene in ["APP", "PSEN1", "PSEN2"]:
        return (
            "Neurodegenerative disorder",
            "Neurologic",
            "Autosomal Dominant",
            "Supportive neurological care"
        )

    if gene in ["BRCA1", "BRCA2"]:
        return (
            "Hereditary breast and ovarian cancer",
            "Oncologic",
            "Autosomal Dominant",
            "Targeted cancer therapy"
        )

    return (
        "Unknown genetic condition",
        "Unknown",
        "Unknown",
        "Symptomatic treatment"
    )

# ===============================
# CORE BUILDER (Dataset 2 schema)
# ===============================
def build_csv_from_vcf(vcf_path):
    vcf_df = parse_vcf(vcf_path)
    records = []

    for _, row in vcf_df.iterrows():
        gene, variant_type = extract_gene_variant(row["INFO"])
        clnsig = extract_clnsig(row["INFO"])
        af = extract_af(row["INFO"])

        risk_prob, risk_level = risk_engine(variant_type, clnsig, af)
        evidence = evidence_engine(variant_type)
        disease, disease_type, inheritance, treatment = disease_engine(gene)

        records.append({
            "ID": row["ID"],
            "Chromosome": row["Chromosome"],
            "Position": row["Position"],
            "Gene": gene,
            "Variant": f"{row['REF']}>{row['ALT']}",
            "Variant_Type": variant_type,
            "Disease": disease,
            "Disease_Type": disease_type,
            "Inheritance": inheritance,
            "CLNSIG": clnsig,
            "ClinVar_Review": "AI_inferred",
            "Allele_Frequency": af,
            "Description": "AI-generated clinical interpretation",
            "Treatment": treatment,
            "Risk_Prob": risk_prob,
            "Risk_Level": risk_level,
            "Reported_In_Literature": "Yes" if evidence != "Low" else "No",
            "Evidence_Level": evidence,
            "Report_Date": datetime.today().date()
        })

    return pd.DataFrame(records)

# ===============================
# API ENDPOINT (CSV RESPONSE)
# ===============================
@app.post("/convert-vcf")
async def convert_vcf_to_csv(file: UploadFile = File(...)):
    with tempfile.NamedTemporaryFile(delete=False, suffix=".vcf") as tmp:
        tmp.write(await file.read())
        vcf_path = tmp.name

    df = build_csv_from_vcf(vcf_path)
    os.remove(vcf_path)

    csv_path = tempfile.NamedTemporaryFile(delete=False, suffix=".csv").name
    df.to_csv(csv_path, index=False)

    return FileResponse(
        csv_path,
        media_type="text/csv",
        filename="genomic_dataset_model1.csv"
    )

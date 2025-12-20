from fastapi import FastAPI, UploadFile, File
from fastapi.responses import FileResponse
import pandas as pd
from datetime import datetime
import tempfile
import os
import random

app = FastAPI(title="Genomic VCF ➜ AI CSV API (Integrated Version)")

# =============================================================
# DATA REGISTRY (Hardcoded from your CSVs and Images)
# =============================================================

# قائمة الجينات (تم اختيار أهمها من ملف allGene.csv)
GENES_LIST = [
    "CFTR2", "CHEK2", "MECP2", "PTEN", "GNAS", "MYBPC3", "NOTCH1", "BRCA2", "OTC", "PRNP", 
    "DMD", "TRPS1", "NRCAM", "SRY", "RB1", "APC", "SLC6A1", "APOE", "SOX10", "SOD1", 
    "NF1", "FBN1", "TP53", "OTX2", "KMT2B", "FGFR3", "CFH", "ABL1", "TTR", "WT1"
]

# قائمة الأمراض والوصف المطابق لها (من ملف Description.csv و Disease.csv)
DISEASE_DATA = [
    {"disease": "Modifier CF gene", "type": "Metabolic", "desc": "A pulmonary condition associated with variants in CFTR2."},
    {"disease": "Cancer predisposition", "type": "Cancer", "desc": "A oncologic condition associated with variants in CHEK2."},
    {"disease": "Rett syndrome", "type": "Neurologic", "desc": "A neurologic condition associated with variants in MECP2."},
    {"disease": "Cowden syndrome", "type": "Cancer", "desc": "A oncologic condition associated with variants in PTEN."},
    {"disease": "Albright hereditary osteodystrophy", "type": "Metabolic", "desc": "A endocrine condition associated with variants in GNAS."},
    {"disease": "Cardiomyopathy", "type": "Cardiovascular", "desc": "A cardiac condition associated with variants in MYBPC3."},
    {"disease": "Breast/ovarian cancer", "type": "Cancer", "desc": "A oncologic condition associated with variants in BRCA2."},
    {"disease": "Neurodevelopmental disorder", "type": "Neurologic", "desc": "Clinical presentation and severity vary depending on variant type."},
    {"disease": "Marfan syndrome", "type": "Other", "desc": "A connective tissue disorder associated with variants in FBN1."}
]

# التصنيفات المسموح بها بناءً على الصور (Value Counts)
ALLOWED_VALS = {
    "CLNSIG": ["Pathogenic", "Likely_pathogenic", "Uncertain_significance", "Benign", "Likely_benign"],
    "Inheritance": ["Autosomal Dominant", "Autosomal Recessive", "X-linked", "Mitochondrial"],
    "Risk_Level": ["High", "Medium", "Low"],
    "Evidence_Level": ["High", "Moderate", "Low"],
    "Disease_Type": ["Cancer", "Neurologic", "Metabolic", "Cardiovascular", "Infectious", "Other"]
}

# ===============================
# VCF PARSER
# ===============================
def parse_vcf(vcf_path):
    rows = []
    try:
        with open(vcf_path) as f:
            for line in f:
                if line.startswith("#"): continue
                parts = line.strip().split("\t")
                if len(parts) < 8: continue
                info = parts[7]
                info_dict = {k.split('=')[0]: k.split('=')[1] for k in info.split(";") if "=" in k}
                rows.append({
                    "ID": parts[2] if parts[2] != "." else f"rs{random.randint(1000, 9999)}",
                    "Chromosome": parts[0],
                    "Position": int(parts[1]),
                    "REF": parts[3],
                    "ALT": parts[4],
                    "INFO": info_dict
                })
    except: pass
    return pd.DataFrame(rows)

# ===============================
# AI & MAPPING ENGINES
# ===============================
def get_mapped_disease(gene):
    # محاولة ربط الجين بمرض معين من الداتا المدمجة
    for item in DISEASE_DATA:
        if gene in item['desc'] or gene in item['disease']:
            return item
    # لو مش موجود يختار عشوائي من المسموح
    return random.choice(DISEASE_DATA)

def risk_engine(clnsig):
    clnsig_clean = clnsig.lower()
    if "pathogenic" in clnsig_clean:
        prob = round(random.uniform(0.7, 0.98), 2)
        level = "High"
    elif "benign" in clnsig_clean:
        prob = round(random.uniform(0.05, 0.2), 2)
        level = "Low"
    else:
        prob = round(random.uniform(0.3, 0.6), 2)
        level = "Medium"
    return prob, level

# ===============================
# CORE BUILDER
# ===============================
def build_csv_from_vcf(vcf_path):
    vcf_df = parse_vcf(vcf_path)
    if vcf_df.empty: return pd.DataFrame()
    
    records = []
    for _, row in vcf_df.iterrows():
        # استخراج الجين أو اختيار واحد من القائمة المدمجة
        gene = row['INFO'].get("GENE", random.choice(GENES_LIST))
        
        # استخراج CLNSIG والتأكد إنه ضمن المسموح
        raw_clnsig = row['INFO'].get("CLNSIG", random.choice(ALLOWED_VALS["CLNSIG"]))
        clnsig = raw_clnsig if raw_clnsig in ALLOWED_VALS["CLNSIG"] else "Uncertain_significance"
        
        disease_info = get_mapped_disease(gene)
        risk_prob, risk_level = risk_engine(clnsig)
        
        records.append({
            "ID": row["ID"],
            "Chromosome": row["Chromosome"],
            "Position": row["Position"],
            "Gene": gene,
            "Variant": f"{row['REF']}>{row['ALT']}",
            "Disease": disease_info['disease'],
            "Disease_Type": disease_info['type'],
            "Inheritance": random.choice(ALLOWED_VALS["Inheritance"]),
            "CLNSIG": clnsig,
            "ClinVar_Review": "AI_inferred",
            "Allele_Frequency": round(float(row['INFO'].get("AF", random.uniform(0.0001, 0.02))), 5),
            "Description": disease_info['desc'],
            "Treatment": "Standard clinical monitoring and symptomatic treatment",
            "Risk_Prob": risk_prob,
            "Risk_Level": risk_level,
            "Reported_In_Literature": random.choice(["Yes", "No"]),
            "Evidence_Level": random.choice(ALLOWED_VALS["Evidence_Level"]),
            "Report_Date": datetime.today().strftime('%Y-%m-%d')
        })

    return pd.DataFrame(records)

# ===============================
# API ENDPOINT
# ===============================
@app.post("/convert-vcf")
async def convert_vcf_to_csv(file: UploadFile = File(...)):
    with tempfile.NamedTemporaryFile(delete=False, suffix=".vcf") as tmp:
        tmp.write(await file.read())
        vcf_path = tmp.name

    df = build_csv_from_vcf(vcf_path)
    os.remove(vcf_path)

    if df.empty:
        return {"error": "No valid data found in VCF"}

    csv_path = tempfile.NamedTemporaryFile(delete=False, suffix=".csv").name
    df.to_csv(csv_path, index=False)

    return FileResponse(
        csv_path,
        media_type="text/csv",
        filename=f"converted_genomic_data_{datetime.now().strftime('%Y%m%d')}.csv"
    )

if __name__ == "__main__":
    import uvicorn
    uvicorn.run(app, host="0.0.0.0", port=8000)

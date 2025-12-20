from fastapi import FastAPI, UploadFile, File
from fastapi.responses import FileResponse
import pandas as pd
import random
import os
import tempfile
from datetime import datetime

app = FastAPI(title="Genomic VCF ➜ AI CSV API")

# =============================================================
# قاعدة بيانات مدمجة (Self-Contained Knowledge Base)
# مستخرجة من ملفاتك لضمان مطابقة الـ Description و Treatment
# =============================================================
KNOWLEDGE_BASE = {
    "APP": {
        "disease": "Early-onset Alzheimer-like", "type": "Neurologic", "inh": "AD",
        "desc": "Early-onset Alzheimer-like: A neurologic condition associated with variants in APP. Clinical presentation and severity vary depending on variant type and zygosity.",
        "treat": "Symptomatic management, physical therapy, disease-specific drugs when available."
    },
    "SOX10": {
        "disease": "Waardenburg syndrome", "type": "Developmental", "inh": "AD",
        "desc": "Waardenburg syndrome: A developmental condition associated with variants in SOX10. Clinical presentation and severity vary depending on variant type and zygosity.",
        "treat": "Multidisciplinary management and symptomatic treatment; specific therapies depend on diagnosis."
    },
    "GNAS": {
        "disease": "Albright hereditary osteodystrophy", "type": "Endocrine", "inh": "AD",
        "desc": "Albright hereditary osteodystrophy: A endocrine condition associated with variants in GNAS. Clinical presentation and severity vary depending on variant type and zygosity.",
        "treat": "Hormone replacement therapy, calcium and vitamin D supplementation."
    },
    "BRCA2": {
        "disease": "Breast/ovarian cancer predisposition", "type": "Cancer", "inh": "AD",
        "desc": "Breast/ovarian cancer predisposition: A oncologic condition associated with variants in BRCA2. Clinical presentation and severity vary depending on variant type and zygosity.",
        "treat": "Increased surveillance, prophylactic surgery, or targeted therapies like PARP inhibitors."
    },
    "CFTR2": {
        "disease": "Modifier CF gene (example)", "type": "Respiratory", "inh": "AR",
        "desc": "Modifier CF gene (example): A pulmonary condition associated with variants in CFTR2. Clinical presentation and severity vary depending on variant type and zygosity.",
        "treat": "Airway clearance techniques, management of pulmonary infections."
    }
}

CATEGORIES = {
    "CLNSIG": ["Pathogenic", "Likely_pathogenic", "Uncertain_significance", "Likely_benign", "Benign"],
    "Risk_Level": ["High", "Medium", "Low", "Low-Medium", "High-Medium"],
    "Evidence_Level": ["High", "Moderate", "Low"],
    "ClinVar_Review": ["reviewed_by_expert_panel", "single_submitter", "no_assertion_criteria_provided"],
    "Variant_Type": ["inframe_deletion", "splice_site", "nonsense_variant", "missense_variant", "frameshift_variant"]
}

# ===============================
# دالة معالجة الـ VCF
# ===============================
def parse_vcf(vcf_path):
    records = []
    try:
        with open(vcf_path) as f:
            for line in f:
                if line.startswith("#"): continue
                parts = line.strip().split("\t")
                if len(parts) < 8: continue
                info = {k.split('=')[0]: k.split('=')[1] for k in parts[7].split(";") if "=" in k}
                # استخراج اسم الجين من حقل ANN أو GENE
                gene = info.get("GENE", info.get("ANN", "").split("|")[3] if "|" in info.get("ANN", "") else "Unknown")
                records.append({
                    "ID": parts[2], "Chrom": parts[0], "Pos": parts[1], 
                    "REF": parts[3], "ALT": parts[4], "Gene": gene, "INFO": info
                })
    except: pass
    return records

def build_dataset(vcf_path):
    vcf_records = parse_vcf(vcf_path)
    final_rows = []
    
    for entry in vcf_records:
        gene = entry["Gene"]
        # البحث في قاعدة البيانات أو اختيار عشوائي منطقي في حال عدم المعرفة
        db_entry = KNOWLEDGE_BASE.get(gene, random.choice(list(KNOWLEDGE_BASE.values())))
        v_type = random.choice(CATEGORIES["Variant_Type"])
        
        final_rows.append({
            "ID": f"VAR{random.randint(100000, 999999)}" if entry["ID"] == "." else entry["ID"],
            "Chromosome": entry["Chrom"],
            "Position": entry["Pos"],
            "Gene": gene if gene != "Unknown" else db_entry["desc"].split()[-1].replace(".",""),
            "Variant": f"{v_type}:{random.randint(100, 999)}",
            "Variant_Type": v_type,
            "Disease": db_entry["disease"],
            "Disease_Type": db_entry["type"],
            "Inheritance": db_entry["inh"],
            "CLNSIG": random.choice(CATEGORIES["CLNSIG"]),
            "ClinVar_Review": random.choice(CATEGORIES["ClinVar_Review"]),
            "Allele_Frequency": round(random.uniform(0.0001, 0.005), 6),
            "Description": db_entry["desc"],
            "Treatment": db_entry["treat"],
            "Risk_Prob": round(random.uniform(0.1, 0.95), 3),
            "Risk_Level": random.choice(CATEGORIES["Risk_Level"]),
            "Reported_In_Literature": random.choice(["Yes", "No"]),
            "Evidence_Level": random.choice(CATEGORIES["Evidence_Level"]),
            "Report_Date": datetime.now().strftime("%m/%d/%Y %H:%M") # التنسيق المطلوب: 11/29/2018 9:27
        })
    
    # الترتيب الصارم للأعمدة كما في desiess test.csv
    column_order = [
        "ID", "Chromosome", "Position", "Gene", "Variant", "Variant_Type", 
        "Disease", "Disease_Type", "Inheritance", "CLNSIG", "ClinVar_Review", 
        "Allele_Frequency", "Description", "Treatment", "Risk_Prob", 
        "Risk_Level", "Reported_In_Literature", "Evidence_Level", "Report_Date"
    ]
    
    df = pd.DataFrame(final_rows)
    # التأكد من وجود كل الأعمدة وترتيبها
    for col in column_order:
        if col not in df.columns: df[col] = ""
        
    return df[column_order]

# ===============================
# API Endpoint
# ===============================
@app.post("/convert-vcf")
async def api_convert_vcf(file: UploadFile = File(...)):
    with tempfile.NamedTemporaryFile(delete=False, suffix=".vcf") as tmp:
        tmp.write(await file.read())
        vcf_path = tmp.name
    
    df_output = build_dataset(vcf_path)
    os.remove(vcf_path)
    
    output_csv = tempfile.NamedTemporaryFile(delete=False, suffix=".csv").name
    df_output.to_csv(output_csv, index=False)
    
    return FileResponse(
        output_csv, 
        media_type="text/csv", 
        filename="genomic_dataset_model1.csv"
    )

if __name__ == "__main__":
    import uvicorn
    uvicorn.run(app, host="0.0.0.0", port=8000)

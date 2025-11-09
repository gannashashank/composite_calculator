
!pip install biopython gradio pandas -q

from Bio.SeqUtils.ProtParam import ProteinAnalysis
import gradio as gr
import pandas as pd

STANDARD_AA = set(list("ACDEFGHIKLMNPQRSTVWY"))

def validate_sequence(seq: str):
    seq = seq.strip().upper().replace(" ", "").replace("\n", "").replace("\r", "")
    if not seq:
        return False, "⚠️ Please enter a sequence."
    invalid = sorted(set([ch for ch in seq if ch not in STANDARD_AA]))
    if invalid:
        return False, f"❌ Invalid amino acids found: {', '.join(invalid)}"
    return True, seq

def analyze_sequence(seq: str):
    valid, msg = validate_sequence(seq)
    if not valid:
        return msg, None, None, None

    seq = msg
    pa = ProteinAnalysis(seq)
    aa_counts = pa.count_amino_acids()
    total = len(seq)
    aa_percentage = {k: round((v/total*100 if total>0 else 0.0), 2) for k,v in aa_counts.items()}


    results = {
        "Sequence Length": total,
        "Molecular Weight (Da)": round(pa.molecular_weight(), 2),
        "Isoelectric Point (pI)": round(pa.isoelectric_point(), 2),
        "Aromaticity": round(pa.aromaticity(), 3),
        "Instability Index": round(pa.instability_index(), 2),
        "GRAVY (Hydropathicity)": round(pa.gravy(), 3)
    }
    aa_df = pd.DataFrame({
        "Amino Acid": list(aa_counts.keys()),
        "Count": list(aa_counts.values()),
        "Percentage": [f"{aa_percentage[k]}%" for k in aa_counts.keys()]
    })

    # Pretty summary text
    summary = "\n".join([f"{k}: {v}" for k,v in results.items()])

    return "✅ Sequence analyzed successfully!", summary, aa_df, seq

desc_text = """
### 🧬 Amino Acid Calculator
Enter a **protein sequence** (single-letter amino acid codes: A, C, D, E... Y).  
The app will calculate:
- Amino acid composition  
- Molecular weight  
- Isoelectric point (pI)  
- Aromaticity  
- Instability index  
- GRAVY (hydropathicity)
"""

demo = gr.Interface(
    fn=analyze_sequence,
    inputs=gr.Textbox(lines=5, placeholder="Paste your amino acid sequence here...", label="Protein Sequence"),
    outputs=[
        gr.Textbox(label="Status"),
        gr.Textbox(label="Summary of Results"),
        gr.Dataframe(label="Amino Acid Composition"),
        gr.Textbox(label="Cleaned Sequence")
    ],
    title="Amino Acid Calculator (BioPython + Gradio)",
    description=desc_text,
    allow_flagging="never",
    examples=[
        ["ACDEFGHIKLMNPQRSTVWY"],
        ["MENSDSKQLIVQRLQ"],
        ["MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQR"]
    ]
)

demo.launch(debug=True)

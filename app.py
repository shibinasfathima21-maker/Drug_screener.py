import streamlit as st
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski

st.title("FSKP Drug Screener ")
st.markdown("**By SHIBINAS**")
st.markdown("Enter a SMILES and check if your molecule can become a drug!")
st.write("Enter SMILES, check if it's Drug-Like (Lipinski's Rule)")
# Example drugs
examples = {
    "Paracetamol (Fever)": "CC(=O)Nc1ccc(O)cc1",
    "Aspirin (Pain)": "CC(=O)Oc1ccccc1C(=O)O",
    "Caffeine (Energy)": "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "Vitamin C": "OCC(O)C1OC(=O)C(O)=C1O",
    "Metformin (Diabetes)": "CN(C)C(=N)N=C(N)N"
}
choice = st.selectbox("Try an Example Drug:", ["-- Choose --"] + list(examples.keys()))
if choice != "-- Choose --":
    smiles_input = examples[choice]
    
smiles_input = st.text_area("Enter SMILES (one per line)", value=examples.get(choice, "") if choice != "-- Choose --" else "")
if st.button("Screen Molecules"):
    lines = [s.strip() for s in smiles_input.split("\n") if s.strip()]
    results = []
    for smiles in lines:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            results.append({"SMILES": smiles, "Result": "Invalid SMILES ❌"})
            continue
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)
        drug_like = "Drug-Like ✅" if (mw <= 500 and logp <= 5 and hbd <= 5 and hba <= 10) else "Not Drug-Like ❌"
        results.append({"SMILES": smiles, "MW": round(mw,2), "LogP": round(logp,2), "HBD": hbd, "HBA": hba, "Result": drug_like})
    
    df = pd.DataFrame(results)
    st.dataframe(df)
    st.download_button("Download Excel", df.to_csv(index=False), "results.csv", "text/csv")
    st.success("Screening Complete!")

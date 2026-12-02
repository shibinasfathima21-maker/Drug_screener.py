import streamlit as st
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski

st.title("💊 Drug Screener - MSc Chemistry Project")
st.write("Enter SMILES, check if it's Drug-Like (Lipinski's Rule)")

smiles_input = st.text_area("Enter SMILES (one per line)", "CC(=O)OC1=CC=CC=C1C(=O)O\nCC(=O)NC1=CC=C(C=C1)O")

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

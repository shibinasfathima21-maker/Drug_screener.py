import streamlit as st
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, Draw, Crippen
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem import Descriptors, Lipinski

st.title(" Drug Screener ")
st.markdown("**By SHIBINAS**")
st.markdown("Enter a SMILES and check if your molecule can become a drug!")
# --- SEARCH BAR ---
st.markdown("---")
search = st.text_input("🔍 Search Molecule by Name or SMILES:", placeholder="Type Paracetamol, Adamantane, F, CC...")

# Your Searchable Library
search_library = {
    "Paracetamol (Fever)": "CC(=O)Nc1ccc(O)cc1",
    "Aspirin (Pain)": "CC(=O)Oc1ccccc1C(=O)O",
    "Caffeine (Energy)": "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "Vitamin C": "OCC(O)C1OC(O)C(O)=C1O",
    "Metformin (Diabetes)": "CN(C)C(=N)N=C(N)N",
    "Adamantane (Parent)": "C1C2CC3CC1CC(C2)C3",
    "F3 - 2,4,8-Trifluoro Adamantane (My Thesis)": "FC12CC3(F)CC(C1)CC(C3)(F)C2",
    "Cl3 - 2,4,8-Trichloro Adamantane (My Thesis)": "ClC12CC3(Cl)CC(C1)CC(C3)(Cl)C2",
    "Br3 - 2,4,8-Tribromo Adamantane (My Thesis)": "BrC12CC3(Br)CC(C1)CC(C3)(Br)C2",
    "I3 - 2,4,8-Triiodo Adamantane (My Thesis)": "IC12CC3(I)CC(C1)CC(C3)(I)C2",
    "CH3 - 2,4,8-Trimethyl Adamantane (My Thesis)": "CC12CC3(C)CC(C1)CC(C3)(C)C2",
}

if search:
    st.subheader(f"Results for '{search}':")
    found = False
    for name, smi in search_library.items():
        # Search matches Name OR SMILES
        if search.lower() in name.lower() or search.lower() in smi.lower():
            found = True
            mol = Chem.MolFromSmiles(smi)
            if mol:
                mw = Descriptors.MolWt(mol)
                logp = Crippen.MolLogP(mol)
                st.success(f"**{name}**")
                st.write(f"SMILES: `{smi}` | MW: {mw:.2f} | LogP: {logp:.2f}")
                st.image(Draw.MolToImage(mol, size=(250,250)))
    if not found:
        st.warning(f"No molecule found for '{search}'. Try 'Paracetamol' or 'F3' or 'CC'")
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

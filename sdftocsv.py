import os
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, Crippen
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

SDF_FOLDER = r"C:\Users\mohan\Downloads\mol\mol"
OUTPUT_CSV = r"C:\Users\mohan\Downloads\pubchem_all_molecules.csv"

rows = []

for sdf_file in os.listdir(SDF_FOLDER):
    if not sdf_file.lower().endswith(".sdf"):
        continue

    sdf_path = os.path.join(SDF_FOLDER, sdf_file)

    supplier = Chem.SDMolSupplier(sdf_path, removeHs=False)

    for mol_id, mol in enumerate(supplier):
        if mol is None:
            continue

        row = {
            "source_sdf": sdf_file,
            "mol_index": mol_id,
        }

        # ---------- STRUCTURE ----------
        row["Structure_MOL"] = Chem.MolToMolBlock(mol)

        # ---------- IDENTIFIERS ----------
        row["SMILES"] = Chem.MolToSmiles(mol)
        row["InChI"] = Chem.MolToInchi(mol)
        row["InChIKey"] = Chem.InchiToInchiKey(row["InChI"])
        row["Formula"] = rdMolDescriptors.CalcMolFormula(mol)

        # ---------- 2D DESCRIPTORS ----------
        row["MolWt"] = Descriptors.MolWt(mol)
        row["LogP"] = Crippen.MolLogP(mol)
        row["TPSA"] = rdMolDescriptors.CalcTPSA(mol)
        row["HBD"] = rdMolDescriptors.CalcNumHBD(mol)
        row["HBA"] = rdMolDescriptors.CalcNumHBA(mol)
        row["RotBonds"] = Descriptors.NumRotatableBonds(mol)
        row["Rings"] = rdMolDescriptors.CalcNumRings(mol)
        row["FractionCSP3"] = rdMolDescriptors.CalcFractionCSP3(mol)

        # ---------- 3D DESCRIPTORS ----------
        if mol.GetNumConformers() > 0:
            row["RadiusGyration"] = rdMolDescriptors.CalcRadiusOfGyration(mol)
            row["Asphericity"] = rdMolDescriptors.CalcAsphericity(mol)
            row["Eccentricity"] = rdMolDescriptors.CalcEccentricity(mol)
            row["InertialShapeFactor"] = rdMolDescriptors.CalcInertialShapeFactor(mol)

            row["PMI1"] = rdMolDescriptors.CalcPMI1(mol)
            row["PMI2"] = rdMolDescriptors.CalcPMI2(mol)
            row["PMI3"] = rdMolDescriptors.CalcPMI3(mol)
        else:
            row["RadiusGyration"] = None
            row["Asphericity"] = None
            row["Eccentricity"] = None
            row["InertialShapeFactor"] = None
            row["PMI1"] = row["PMI2"] = row["PMI3"] = None

        # ---------- ATOMIC COORDINATES ----------
        if mol.GetNumConformers() > 0:
            conf = mol.GetConformer()
            row["Atom_Coordinates"] = "; ".join(
                f"{a.GetSymbol()}({conf.GetAtomPosition(a.GetIdx()).x:.3f},"
                f"{conf.GetAtomPosition(a.GetIdx()).y:.3f},"
                f"{conf.GetAtomPosition(a.GetIdx()).z:.3f})"
                for a in mol.GetAtoms()
            )
        else:
            row["Atom_Coordinates"] = None

        # ---------- PUBCHEM TAGS ----------
        for prop in mol.GetPropNames():
            row[prop] = mol.GetProp(prop)

        rows.append(row)

df = pd.DataFrame(rows)
df.to_csv(OUTPUT_CSV, index=False)

print("\n====================================")
print("PubChem SDF → ONE CSV (with structure)")
print(f"Molecules written: {len(df)}")
print(f"Output file: {OUTPUT_CSV}")
print("====================================\n")

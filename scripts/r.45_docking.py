
"""用冻结对接姿势、受体和核对结果重建汇总表与图件。"""
from pathlib import Path
import os
import sys
import csv
import json
import subprocess

project = Path(__file__).resolve().parent
r = project / "45_docking" / "docking_logs"
g = r / "peramivir_gpx3"
if len(sys.argv) == 2:
    out = Path(sys.argv[1]).resolve()
    out.mkdir(parents=True, exist_ok=True)
    fields=["compound","target","ligand_source","receptor_source","search_center_A","search_size_A","exhaustiveness","seed","best_kcal_mol","second_kcal_mol","pose_validation","best_contacts_4A","best_hydrogen_bonds","confidence_or_structure_note","figure_prefix","status"]
    pae="AlphaFold Q5KU26 v6 PAE inaccessible: EBI HTTP 403; pLDDT is not PAE"
    rows=[]
    rows.append(dict(compound="FIDAXOMICIN",target="COLEC12",ligand_source="RCSB FI8 Corina ideal coordinates, not crystal-bound conformation",receptor_source="AlphaFold Q5KU26 v6",search_center_A="9.651;1.942;-1.071",search_size_A="177.5;102.2;223.6",exhaustiveness=8,seed=20261123,best_kcal_mol=-8.294,second_kcal_mol=-8.140,pose_validation="Previously checked candidate; see FI8_candidate_notes.md",best_contacts_4A="174;177;178;180;181;184;328;329;331;332;335;336;624;626;634",best_hydrogen_bonds="not assessed by current geometry script",confidence_or_structure_note=pae,figure_prefix="FI8_",status="docked; candidate sites"))
    for drug,folder in [("NATAMYCIN","natamycin_rigid"),("DIQUAFOSOL","diquafosol"),("PERAMIVIR","peramivir_gpx3")]:
     j=json.loads((r/folder/"pose_validation.json").read_text()); hb=json.loads((r/folder/"hydrogen_bond_geometry.json").read_text()); a=j["poses"][0];b=j["poses"][1]
     if drug=="PERAMIVIR":
      box=json.loads((g/"GPX3_blind_box.json").read_text()); center=";".join(f"{x:.4f}" for x in box["center"]); size=";".join(f"{x:.4f}" for x in box["size"])
      contacts=a["residues_within_4A"]; note="2R37 Sec73 to Gly mutant; repaired side chains; original 3013 crystal heavy atoms max displacement 1.5913e-14 A before PDB rounding"; source="Frozen GraphBAN SMILES, generated RDKit 3D; five stereocenters"; receptor="2R37 GPX3 dimer repaired with OpenMM"
     else:
      center="9.651;1.942;-1.071";size="177.5;102.2;223.6";contacts=a["contact_residues_4A"];note=pae
      source="PubChem CID 5284447 frozen 3D; rigid macrocycle" if drug=="NATAMYCIN" else "Frozen 02.gen3d.sdf and matching PDBQT"
      receptor="AlphaFold Q5KU26 v6"
     checks="9/9 geometric neighbor topology and 3D stereochemistry match frozen input; max bond difference <0.05 A"
     rows.append(dict(compound=drug,target="GPX3" if drug=="PERAMIVIR" else "COLEC12",ligand_source=source,receptor_source=receptor,search_center_A=center,search_size_A=size,exhaustiveness=8 if drug=="DIQUAFOSOL" else 16,seed=20261123 if drug=="DIQUAFOSOL" else 42,best_kcal_mol=a["affinity_kcal_mol"],second_kcal_mol=b["affinity_kcal_mol"],pose_validation=checks,best_contacts_4A=";".join(f'{x["chain"]}:{x["name"]}{x["residue"]}' for x in contacts),best_hydrogen_bonds=str(len(hb["poses"][0]["hydrogen_bonds"]))+" predicted geometry candidates; see hydrogen_bond_geometry.json",confidence_or_structure_note=note,figure_prefix=drug+"_",status="docked; computational candidate"))
    rows.append(dict(compound="PLICAMYCIN",target="COLEC12",ligand_source="QWP reference investigated",receptor_source="AlphaFold Q5KU26 v6",pose_validation="not evaluated",confidence_or_structure_note=pae,status="not docked: QWP connectivity inconsistent and RDKit conformer generation failed"))
    rows.sort(key=lambda x:["FIDAXOMICIN","NATAMYCIN","DIQUAFOSOL","PLICAMYCIN","PERAMIVIR"].index(x["compound"]))
    with (out/"01.Table2_docking_summary.csv").open("w",newline="") as f:
     w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
    print("wrote",len(rows),"rows")
    for part in ("fi8_png", "fi8_pdf", "natamycin_png", "natamycin_pdf", "diquafosol_png", "diquafosol_pdf", "peramivir_png", "peramivir_pdf"):
        subprocess.run([sys.executable, str(Path(__file__).resolve()), "--part", part, str(out)], check=True)
elif len(sys.argv) == 4 and sys.argv[1] == "--part":
    part = sys.argv[2]
    out = Path(sys.argv[3]).resolve()
    os.chdir(out)
    if part == "fi8_png":
        from pymol import cmd
        cmd.reinitialize()
        cmd.load(str(project / "00_resources/docking/AF-Q5KU26-F1-model_v6.pdb"),"COLEC12")
        cmd.load(str(r / "FI8.pose.pdbqt"),"poses")
        print("pose states",cmd.count_states("poses"),flush=True)
        cmd.create("candidate1","poses",1,1)
        cmd.create("candidate2","poses",2,1)
        print("candidate atom counts",cmd.count_atoms("candidate1"),cmd.count_atoms("candidate2"),flush=True)
        if cmd.count_states("poses")!=9 or cmd.count_atoms("candidate1")!=79 or cmd.count_atoms("candidate2")!=79:
         raise ValueError("Unexpected pose states or atoms")
        cmd.hide("everything","all")
        cmd.show("cartoon","COLEC12")
        cmd.color("gray70","COLEC12")
        cmd.show("sticks","candidate1 or candidate2")
        cmd.color("orange","candidate1")
        cmd.color("cyan","candidate2")
        cmd.set("ray_opaque_background",1)
        cmd.set("antialias",2)
        cmd.bg_color("white")
        cmd.orient("COLEC12")
        cmd.zoom("COLEC12",8)
        cmd.png("FI8_candidates_overall.png",width=1600,height=1200,dpi=300,ray=1)
        cmd.hide("sticks","candidate2")
        cmd.select("contacts1","byres (COLEC12 within 4 of candidate1)")
        cmd.show("sticks","contacts1")
        cmd.color("gray50","contacts1")
        cmd.orient("candidate1 or contacts1")
        cmd.zoom("candidate1 or contacts1",7)
        cmd.png("FI8_candidate1_pocket.png",width=1600,height=1200,dpi=300,ray=1)
        cmd.hide("sticks","contacts1 or candidate1")
        cmd.show("sticks","candidate2")
        cmd.select("contacts2","byres (COLEC12 within 4 of candidate2)")
        cmd.show("sticks","contacts2")
        cmd.color("gray50","contacts2")
        cmd.orient("candidate2 or contacts2")
        cmd.zoom("candidate2 or contacts2",7)
        cmd.png("FI8_candidate2_pocket.png",width=1600,height=1200,dpi=300,ray=1)
        print("contact atoms",cmd.count_atoms("contacts1"),cmd.count_atoms("contacts2"),flush=True)
        cmd.quit()
    elif part == "fi8_pdf":
        from pymol import cmd
        import matplotlib
        matplotlib.use("pdf")
        import matplotlib.pyplot as plt
        from matplotlib.collections import LineCollection
        import numpy as np

        cmd.reinitialize()
        cmd.load(str(project / "00_resources/docking/AF-Q5KU26-F1-model_v6.pdb"),"COLEC12")
        cmd.load(str(r / "FI8.pose.pdbqt"),"poses")
        assert cmd.count_states("poses")==9
        cmd.create("candidate1","poses",1,1)
        cmd.create("candidate2","poses",2,1)
        assert cmd.count_atoms("candidate1")==79 and cmd.count_atoms("candidate2")==79
        cmd.select("contacts1","byres (COLEC12 within 4 of candidate1)")
        cmd.select("contacts2","byres (COLEC12 within 4 of candidate2)")
        print("candidate atoms",cmd.count_atoms("candidate1"),cmd.count_atoms("candidate2"),"contact atoms",cmd.count_atoms("contacts1"),cmd.count_atoms("contacts2"),flush=True)
        assert cmd.count_atoms("contacts1")==143 and cmd.count_atoms("contacts2")==190

        for view,selection,ligands,outname in [
         ("overall","COLEC12",["candidate1","candidate2"],"FI8_candidates_overall.pdf"),
         ("first","candidate1 or contacts1",["candidate1"],"FI8_candidate1_pocket.pdf"),
         ("second","candidate2 or contacts2",["candidate2"],"FI8_candidate2_pocket.pdf")]:
         cmd.orient(selection)
         rotation=np.array(cmd.get_view()[:9]).reshape(3,3)
         protein=cmd.get_model("COLEC12 and name CA")
         protein_xyz=np.array([atom.coord for atom in protein.atom])@rotation
         ca_segments=[]
         for i in range(len(protein.atom)-1):
          a,b=protein.atom[i:i+2]
          if a.chain==b.chain and int(b.resi)==int(a.resi)+1 and np.linalg.norm(protein_xyz[i+1]-protein_xyz[i])<5:
           ca_segments.append([protein_xyz[i,:2],protein_xyz[i+1,:2]])
         fig,ax=plt.subplots(figsize=(8,6))
         ax.set_facecolor("white")
         ax.add_collection(LineCollection(ca_segments,colors="#b4b4b4" if view=="overall" else "#dedede",linewidths=1.1 if view=="overall" else .6,zorder=1))
         limits=[]
         if view=="overall":limits.append(protein_xyz[:,:2])
         if view!="overall":
          contact=cmd.get_model("contacts1" if view=="first" else "contacts2")
          cp=np.array([a.coord for a in contact.atom])@rotation
          lines=[[cp[b.index[0],:2],cp[b.index[1],:2]] for b in contact.bond if contact.atom[b.index[0]].symbol.upper()!="H" and contact.atom[b.index[1]].symbol.upper()!="H"]
          ax.add_collection(LineCollection(lines,colors="#707070",linewidths=1.2,zorder=2))
          limits.append(cp[:,:2])
         for lig in ligands:
          m=cmd.get_model(lig)
          coords=np.array([a.coord for a in m.atom])@rotation
          heavy=np.array([a.symbol.upper()!="H" for a in m.atom])
          lines=[[coords[b.index[0],:2],coords[b.index[1],:2]] for b in m.bond if heavy[b.index[0]] and heavy[b.index[1]]]
          col="#ed8b13" if lig=="candidate1" else "#00aab5"
          ax.add_collection(LineCollection(lines,colors=col,linewidths=2.2,zorder=3))
          ax.scatter(coords[heavy,0],coords[heavy,1],s=4,c=col,linewidths=0,zorder=4)
          limits.append(coords[heavy,:2])
         limits=np.concatenate(limits)
         xmin,ymin=limits.min(axis=0);xmax,ymax=limits.max(axis=0)
         margin=8 if view=="overall" else 7
         ax.set_xlim(xmin-margin,xmax+margin);ax.set_ylim(ymin-margin,ymax+margin)
         ax.set_aspect("equal",adjustable="box");ax.axis("off")
         fig.subplots_adjust(left=.01,right=.99,bottom=.01,top=.99)
         fig.savefig(outname,format="pdf",facecolor="white")
         plt.close(fig)
         print(outname,"view",view,"protein_CA",len(protein.atom),flush=True)
        cmd.quit()
    elif part == "natamycin_png":
        from pymol import cmd
        cmd.reinitialize()
        cmd.load(str(project / "00_resources/docking/AF-Q5KU26-F1-model_v6.pdb"),"COLEC12")
        cmd.load(str(r / "natamycin_rigid/pose.pdbqt"),"poses")
        print("pose states",cmd.count_states("poses"),flush=True)
        cmd.create("candidate1","poses",1,1)
        cmd.create("candidate2","poses",2,1)
        print("candidate atom counts",cmd.count_atoms("candidate1"),cmd.count_atoms("candidate2"),flush=True)
        if cmd.count_states("poses")!=9:
         raise ValueError("Unexpected pose states or atoms")
        cmd.hide("everything","all")
        cmd.show("cartoon","COLEC12")
        cmd.color("gray70","COLEC12")
        cmd.show("sticks","candidate1 or candidate2")
        cmd.color("orange","candidate1")
        cmd.color("cyan","candidate2")
        cmd.set("ray_opaque_background",1)
        cmd.set("antialias",2)
        cmd.bg_color("white")
        cmd.orient("COLEC12")
        cmd.zoom("COLEC12",8)
        cmd.png("NATAMYCIN_candidates_overall.png",width=1600,height=1200,dpi=300,ray=1)
        cmd.hide("sticks","candidate2")
        cmd.select("contacts1","byres (COLEC12 within 4 of candidate1)")
        cmd.show("sticks","contacts1")
        cmd.color("gray50","contacts1")
        cmd.orient("candidate1 or contacts1")
        cmd.zoom("candidate1 or contacts1",7)
        cmd.png("NATAMYCIN_candidate1_pocket.png",width=1600,height=1200,dpi=300,ray=1)
        cmd.hide("sticks","contacts1 or candidate1")
        cmd.show("sticks","candidate2")
        cmd.select("contacts2","byres (COLEC12 within 4 of candidate2)")
        cmd.show("sticks","contacts2")
        cmd.color("gray50","contacts2")
        cmd.orient("candidate2 or contacts2")
        cmd.zoom("candidate2 or contacts2",7)
        cmd.png("NATAMYCIN_candidate2_pocket.png",width=1600,height=1200,dpi=300,ray=1)
        print("contact atoms",cmd.count_atoms("contacts1"),cmd.count_atoms("contacts2"),flush=True)
        cmd.quit()
    elif part == "natamycin_pdf":
        from pymol import cmd
        import matplotlib
        matplotlib.use("pdf")
        import matplotlib.pyplot as plt
        from matplotlib.collections import LineCollection
        import numpy as np

        cmd.reinitialize()
        cmd.load(str(project / "00_resources/docking/AF-Q5KU26-F1-model_v6.pdb"),"COLEC12")
        cmd.load(str(r / "natamycin_rigid/pose.pdbqt"),"poses")
        assert cmd.count_states("poses")==9
        cmd.create("candidate1","poses",1,1)
        cmd.create("candidate2","poses",2,1)
        cmd.select("contacts1","byres (COLEC12 within 4 of candidate1)")
        cmd.select("contacts2","byres (COLEC12 within 4 of candidate2)")
        print("candidate atoms",cmd.count_atoms("candidate1"),cmd.count_atoms("candidate2"),"contact atoms",cmd.count_atoms("contacts1"),cmd.count_atoms("contacts2"),flush=True)

        for view,selection,ligands,outname in [
         ("overall","COLEC12",["candidate1","candidate2"],"NATAMYCIN_candidates_overall.pdf"),
         ("first","candidate1 or contacts1",["candidate1"],"NATAMYCIN_candidate1_pocket.pdf"),
         ("second","candidate2 or contacts2",["candidate2"],"NATAMYCIN_candidate2_pocket.pdf")]:
         cmd.orient(selection)
         rotation=np.array(cmd.get_view()[:9]).reshape(3,3)
         protein=cmd.get_model("COLEC12 and name CA")
         protein_xyz=np.array([atom.coord for atom in protein.atom])@rotation
         ca_segments=[]
         for i in range(len(protein.atom)-1):
          a,b=protein.atom[i:i+2]
          if a.chain==b.chain and int(b.resi)==int(a.resi)+1 and np.linalg.norm(protein_xyz[i+1]-protein_xyz[i])<5:
           ca_segments.append([protein_xyz[i,:2],protein_xyz[i+1,:2]])
         fig,ax=plt.subplots(figsize=(8,6))
         ax.set_facecolor("white")
         ax.add_collection(LineCollection(ca_segments,colors="#b4b4b4" if view=="overall" else "#dedede",linewidths=1.1 if view=="overall" else .6,zorder=1))
         limits=[]
         if view=="overall":limits.append(protein_xyz[:,:2])
         if view!="overall":
          contact=cmd.get_model("contacts1" if view=="first" else "contacts2")
          cp=np.array([a.coord for a in contact.atom])@rotation
          lines=[[cp[b.index[0],:2],cp[b.index[1],:2]] for b in contact.bond if contact.atom[b.index[0]].symbol.upper()!="H" and contact.atom[b.index[1]].symbol.upper()!="H"]
          ax.add_collection(LineCollection(lines,colors="#707070",linewidths=1.2,zorder=2))
          limits.append(cp[:,:2])
         for lig in ligands:
          m=cmd.get_model(lig)
          coords=np.array([a.coord for a in m.atom])@rotation
          heavy=np.array([a.symbol.upper()!="H" for a in m.atom])
          lines=[[coords[b.index[0],:2],coords[b.index[1],:2]] for b in m.bond if heavy[b.index[0]] and heavy[b.index[1]]]
          col="#ed8b13" if lig=="candidate1" else "#00aab5"
          ax.add_collection(LineCollection(lines,colors=col,linewidths=2.2,zorder=3))
          ax.scatter(coords[heavy,0],coords[heavy,1],s=4,c=col,linewidths=0,zorder=4)
          limits.append(coords[heavy,:2])
         limits=np.concatenate(limits)
         xmin,ymin=limits.min(axis=0);xmax,ymax=limits.max(axis=0)
         margin=8 if view=="overall" else 7
         ax.set_xlim(xmin-margin,xmax+margin);ax.set_ylim(ymin-margin,ymax+margin)
         ax.set_aspect("equal",adjustable="box");ax.axis("off")
         fig.subplots_adjust(left=.01,right=.99,bottom=.01,top=.99)
         fig.savefig(outname,format="pdf",facecolor="white")
         plt.close(fig)
         print(outname,"view",view,"protein_CA",len(protein.atom),flush=True)
        cmd.quit()
    elif part == "diquafosol_png":
        from pymol import cmd
        cmd.reinitialize()
        cmd.load(str(project / "00_resources/docking/AF-Q5KU26-F1-model_v6.pdb"),"COLEC12")
        cmd.load(str(r / "diquafosol/pose.pdbqt"),"poses")
        print("pose states",cmd.count_states("poses"),flush=True)
        cmd.create("candidate1","poses",1,1)
        cmd.create("candidate2","poses",2,1)
        print("candidate atom counts",cmd.count_atoms("candidate1"),cmd.count_atoms("candidate2"),flush=True)
        if cmd.count_states("poses")!=9:
         raise ValueError("Unexpected pose states or atoms")
        cmd.hide("everything","all")
        cmd.show("cartoon","COLEC12")
        cmd.color("gray70","COLEC12")
        cmd.show("sticks","candidate1 or candidate2")
        cmd.color("orange","candidate1")
        cmd.color("cyan","candidate2")
        cmd.set("ray_opaque_background",1)
        cmd.set("antialias",2)
        cmd.bg_color("white")
        cmd.orient("COLEC12")
        cmd.zoom("COLEC12",8)
        cmd.png("DIQUAFOSOL_candidates_overall.png",width=1600,height=1200,dpi=300,ray=1)
        cmd.hide("sticks","candidate2")
        cmd.select("contacts1","byres (COLEC12 within 4 of candidate1)")
        cmd.show("sticks","contacts1")
        cmd.color("gray50","contacts1")
        cmd.orient("candidate1 or contacts1")
        cmd.zoom("candidate1 or contacts1",7)
        cmd.png("DIQUAFOSOL_candidate1_pocket.png",width=1600,height=1200,dpi=300,ray=1)
        cmd.hide("sticks","contacts1 or candidate1")
        cmd.show("sticks","candidate2")
        cmd.select("contacts2","byres (COLEC12 within 4 of candidate2)")
        cmd.show("sticks","contacts2")
        cmd.color("gray50","contacts2")
        cmd.orient("candidate2 or contacts2")
        cmd.zoom("candidate2 or contacts2",7)
        cmd.png("DIQUAFOSOL_candidate2_pocket.png",width=1600,height=1200,dpi=300,ray=1)
        print("contact atoms",cmd.count_atoms("contacts1"),cmd.count_atoms("contacts2"),flush=True)
        cmd.quit()
    elif part == "diquafosol_pdf":
        from pymol import cmd
        import matplotlib
        matplotlib.use("pdf")
        import matplotlib.pyplot as plt
        from matplotlib.collections import LineCollection
        import numpy as np

        cmd.reinitialize()
        cmd.load(str(project / "00_resources/docking/AF-Q5KU26-F1-model_v6.pdb"),"COLEC12")
        cmd.load(str(r / "diquafosol/pose.pdbqt"),"poses")
        assert cmd.count_states("poses")==9
        cmd.create("candidate1","poses",1,1)
        cmd.create("candidate2","poses",2,1)
        cmd.select("contacts1","byres (COLEC12 within 4 of candidate1)")
        cmd.select("contacts2","byres (COLEC12 within 4 of candidate2)")
        print("candidate atoms",cmd.count_atoms("candidate1"),cmd.count_atoms("candidate2"),"contact atoms",cmd.count_atoms("contacts1"),cmd.count_atoms("contacts2"),flush=True)

        for view,selection,ligands,outname in [
         ("overall","COLEC12",["candidate1","candidate2"],"DIQUAFOSOL_candidates_overall.pdf"),
         ("first","candidate1 or contacts1",["candidate1"],"DIQUAFOSOL_candidate1_pocket.pdf"),
         ("second","candidate2 or contacts2",["candidate2"],"DIQUAFOSOL_candidate2_pocket.pdf")]:
         cmd.orient(selection)
         rotation=np.array(cmd.get_view()[:9]).reshape(3,3)
         protein=cmd.get_model("COLEC12 and name CA")
         protein_xyz=np.array([atom.coord for atom in protein.atom])@rotation
         ca_segments=[]
         for i in range(len(protein.atom)-1):
          a,b=protein.atom[i:i+2]
          if a.chain==b.chain and int(b.resi)==int(a.resi)+1 and np.linalg.norm(protein_xyz[i+1]-protein_xyz[i])<5:
           ca_segments.append([protein_xyz[i,:2],protein_xyz[i+1,:2]])
         fig,ax=plt.subplots(figsize=(8,6))
         ax.set_facecolor("white")
         ax.add_collection(LineCollection(ca_segments,colors="#b4b4b4" if view=="overall" else "#dedede",linewidths=1.1 if view=="overall" else .6,zorder=1))
         limits=[]
         if view=="overall":limits.append(protein_xyz[:,:2])
         if view!="overall":
          contact=cmd.get_model("contacts1" if view=="first" else "contacts2")
          cp=np.array([a.coord for a in contact.atom])@rotation
          lines=[[cp[b.index[0],:2],cp[b.index[1],:2]] for b in contact.bond if contact.atom[b.index[0]].symbol.upper()!="H" and contact.atom[b.index[1]].symbol.upper()!="H"]
          ax.add_collection(LineCollection(lines,colors="#707070",linewidths=1.2,zorder=2))
          limits.append(cp[:,:2])
         for lig in ligands:
          m=cmd.get_model(lig)
          coords=np.array([a.coord for a in m.atom])@rotation
          heavy=np.array([a.symbol.upper()!="H" for a in m.atom])
          lines=[[coords[b.index[0],:2],coords[b.index[1],:2]] for b in m.bond if heavy[b.index[0]] and heavy[b.index[1]]]
          col="#ed8b13" if lig=="candidate1" else "#00aab5"
          ax.add_collection(LineCollection(lines,colors=col,linewidths=2.2,zorder=3))
          ax.scatter(coords[heavy,0],coords[heavy,1],s=4,c=col,linewidths=0,zorder=4)
          limits.append(coords[heavy,:2])
         limits=np.concatenate(limits)
         xmin,ymin=limits.min(axis=0);xmax,ymax=limits.max(axis=0)
         margin=8 if view=="overall" else 7
         ax.set_xlim(xmin-margin,xmax+margin);ax.set_ylim(ymin-margin,ymax+margin)
         ax.set_aspect("equal",adjustable="box");ax.axis("off")
         fig.subplots_adjust(left=.01,right=.99,bottom=.01,top=.99)
         fig.savefig(outname,format="pdf",facecolor="white")
         plt.close(fig)
         print(outname,"view",view,"protein_CA",len(protein.atom),flush=True)
        cmd.quit()
    elif part == "peramivir_png":
        from pymol import cmd
        from pathlib import Path
        from rdkit import Chem
        import numpy as np,json
        from scipy.spatial.distance import cdist
        root=r
        p=root/"peramivir_gpx3"
        cmd.reinitialize()
        cmd.load(str(p/"GPX3_minimized_verified.pdb"),"protein")
        cmd.load(str(p/"pose.pdbqt"),"poses")
        assert cmd.count_states("poses")==9
        cmd.create("candidate1","poses",1,1);cmd.create("candidate2","poses",2,1)
        params=Chem.RemoveHsParameters();params.removeDefiningBondStereo=True
        m=Chem.RemoveHs(Chem.SDMolSupplier(str(p/"peramivir.sdf"),removeHs=False)[0],params)
        lines=[l for l in (p/"peramivir.pdbqt").read_text().splitlines() if l.startswith(("ATOM  ","HETATM")) and l.split()[-1] not in ("H","HD")]
        ds=cdist(np.array([[float(l[i:i+8]) for i in (30,38,46)] for l in lines]),m.GetConformer().GetPositions())
        mapping={int(ds[i].argmin()):int(l[6:11]) for i,l in enumerate(lines)}
        assert len(mapping)==m.GetNumHeavyAtoms() and ds.min(axis=1).max()<.005
        hb=json.loads((p/"hydrogen_bond_geometry.json").read_text())
        cmd.hide("everything","all");cmd.bg_color("white")
        cmd.set("ray_opaque_background",1);cmd.set("antialias",2);cmd.set("depth_cue",0)
        cmd.show("cartoon","protein");cmd.color("gray70","protein")
        cmd.set("cartoon_transparency",0.72,"protein")
        cmd.show("sticks","candidate1 or candidate2")
        cmd.color("orange","candidate1");cmd.color("cyan","candidate2")
        cmd.set("stick_radius",0.30,"candidate1 or candidate2")
        cmd.orient("protein")
        base_view=cmd.get_view()
        xyz1=np.array([a.coord for a in cmd.get_model("candidate1 and not elem H").atom])
        xyz2=np.array([a.coord for a in cmd.get_model("candidate2 and not elem H").atom])
        best=None
        for y in range(0,360,30):
         for x in (-60,-30,0,30,60):
          cmd.set_view(base_view);cmd.turn("y",y);cmd.turn("x",x)
          rot=np.array(cmd.get_view()[:9]).reshape(3,3)
          a=(xyz1@rot)[:,:2];b=(xyz2@rot)[:,:2]
          sep=np.linalg.norm(a.mean(axis=0)-b.mean(axis=0))
          overlap=(cdist(a,b)<0.9).sum()
          score=sep-0.25*overlap
          if best is None or score>best[0]:best=(score,cmd.get_view(),y,x)
        cmd.set_view(best[1]);print("overall orientation",best[2],best[3],"score",best[0],flush=True)
        cmd.zoom("protein",5)
        cmd.png("PERAMIVIR_candidates_overall.png",width=1600,height=1200,dpi=300,ray=1)
        for n in (1,2):
         ligand="candidate"+str(n); other="candidate"+str(3-n); contact="contacts"+str(n)
         cmd.hide("sticks",other);cmd.show("sticks",ligand)
         cmd.select(contact,"byres (protein within 4 of "+ligand+")")
         cmd.show("sticks",contact);cmd.color("gray50",contact);cmd.set("stick_radius",0.12,contact);cmd.set("stick_transparency",0.4,contact)
         cmd.set("cartoon_transparency",0.88,"protein")
         for i,b in enumerate(hb["poses"][n-1]["hydrogen_bonds"]):
          ligand_sel=f'{ligand} and id {mapping[b["ligand_atom"]]}'
          protein_sel=f'protein and chain {b["protein_chain"]} and resi {b["protein_residue"]} and name {b["protein_atom"]}'
          cmd.distance(f"hb{n}_{i}",ligand_sel,protein_sel)
         cmd.hide("labels","all");cmd.set("dash_color","marine");cmd.set("dash_width",2.5)
         cmd.orient(ligand+" or "+contact);cmd.turn("y",30);cmd.turn("x",-15);cmd.zoom(ligand+" or "+contact,6)
         cmd.png("PERAMIVIR_candidate%d_pocket.png"%n,width=1600,height=1200,dpi=300,ray=1)
         cmd.hide("sticks",contact);cmd.delete("hb*")
        cmd.quit()
    elif part == "peramivir_pdf":
        from pymol import cmd
        import matplotlib
        matplotlib.use("pdf")
        import matplotlib.pyplot as plt
        from matplotlib.collections import LineCollection
        import numpy as np

        cmd.reinitialize()
        cmd.load(str(r / "peramivir_gpx3/GPX3_minimized_verified.pdb"),"COLEC12")
        cmd.load(str(r / "peramivir_gpx3/pose.pdbqt"),"poses")
        assert cmd.count_states("poses")==9
        cmd.create("candidate1","poses",1,1)
        cmd.create("candidate2","poses",2,1)
        cmd.select("contacts1","byres (COLEC12 within 4 of candidate1)")
        cmd.select("contacts2","byres (COLEC12 within 4 of candidate2)")
        print("candidate atoms",cmd.count_atoms("candidate1"),cmd.count_atoms("candidate2"),"contact atoms",cmd.count_atoms("contacts1"),cmd.count_atoms("contacts2"),flush=True)

        for view,selection,ligands,outname in [
         ("overall","COLEC12",["candidate1","candidate2"],"PERAMIVIR_candidates_overall.pdf"),
         ("first","candidate1 or contacts1",["candidate1"],"PERAMIVIR_candidate1_pocket.pdf"),
         ("second","candidate2 or contacts2",["candidate2"],"PERAMIVIR_candidate2_pocket.pdf")]:
         cmd.orient(selection)
         rotation=np.array(cmd.get_view()[:9]).reshape(3,3)
         protein=cmd.get_model("COLEC12 and name CA")
         protein_xyz=np.array([atom.coord for atom in protein.atom])@rotation
         ca_segments=[]
         for i in range(len(protein.atom)-1):
          a,b=protein.atom[i:i+2]
          if a.chain==b.chain and int(b.resi)==int(a.resi)+1 and np.linalg.norm(protein_xyz[i+1]-protein_xyz[i])<5:
           ca_segments.append([protein_xyz[i,:2],protein_xyz[i+1,:2]])
         fig,ax=plt.subplots(figsize=(8,6))
         ax.set_facecolor("white")
         ax.add_collection(LineCollection(ca_segments,colors="#b4b4b4" if view=="overall" else "#dedede",linewidths=1.1 if view=="overall" else .6,zorder=1))
         limits=[]
         if view=="overall":limits.append(protein_xyz[:,:2])
         if view!="overall":
          contact=cmd.get_model("contacts1" if view=="first" else "contacts2")
          cp=np.array([a.coord for a in contact.atom])@rotation
          lines=[[cp[b.index[0],:2],cp[b.index[1],:2]] for b in contact.bond if contact.atom[b.index[0]].symbol.upper()!="H" and contact.atom[b.index[1]].symbol.upper()!="H"]
          ax.add_collection(LineCollection(lines,colors="#707070",linewidths=1.2,zorder=2))
          limits.append(cp[:,:2])
         for lig in ligands:
          m=cmd.get_model(lig)
          coords=np.array([a.coord for a in m.atom])@rotation
          heavy=np.array([a.symbol.upper()!="H" for a in m.atom])
          lines=[[coords[b.index[0],:2],coords[b.index[1],:2]] for b in m.bond if heavy[b.index[0]] and heavy[b.index[1]]]
          col="#ed8b13" if lig=="candidate1" else "#00aab5"
          ax.add_collection(LineCollection(lines,colors=col,linewidths=2.2,zorder=3))
          ax.scatter(coords[heavy,0],coords[heavy,1],s=4,c=col,linewidths=0,zorder=4)
          limits.append(coords[heavy,:2])
         limits=np.concatenate(limits)
         xmin,ymin=limits.min(axis=0);xmax,ymax=limits.max(axis=0)
         margin=8 if view=="overall" else 7
         ax.set_xlim(xmin-margin,xmax+margin);ax.set_ylim(ymin-margin,ymax+margin)
         ax.set_aspect("equal",adjustable="box");ax.axis("off")
         fig.subplots_adjust(left=.01,right=.99,bottom=.01,top=.99)
         fig.savefig(outname,format="pdf",facecolor="white")
         plt.close(fig)
         print(outname,"view",view,"protein_CA",len(protein.atom),flush=True)
        cmd.quit()
    else:
        raise SystemExit("unknown render part")
else:
    raise SystemExit("usage: r.45_docking.py NEW_OUTPUT_DIRECTORY")

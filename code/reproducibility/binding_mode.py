# -*- coding: utf-8 -*-
"""Binding-mode descriptors from an existing OpenMM MD directory.

Outputs (per system):
  binding_mode.json     summary
  per_residue.csv       contact occupancy and mean ligand-residue nonbonded energy
  hbonds.csv            polar-contact occupancy per protein residue

The per-residue energy is the gas-phase Coulomb + Lennard-Jones interaction
between the ligand and each protein residue (no GB/solvent screening). It is a
hot-spot descriptor, not an MM/GBSA decomposition; label it accordingly.
"""
import argparse
import csv
import json
import os
import pickle
import shutil
import struct

import numpy as np


def patch_dcd(src, dst, natoms):
    shutil.copyfile(src, dst)
    data = open(dst, "rb").read()
    rec = 4 * natoms
    first = data.find(struct.pack("<i", rec))
    start = first + 8 + rec
    frame = 56 + 3 * (8 + rec)
    n = 0
    while start + (n + 1) * frame <= len(data):
        if struct.unpack("<i", data[start + n * frame:start + n * frame + 4])[0] != rec:
            break
        n += 1
    with open(dst, "r+b") as fh:
        fh.seek(8)
        fh.write(struct.pack("<i", n))
    return n


def read_traj(d, work, skip_ns, end_ns, stride):
    import mdtraj as md
    system, topo = pickle.load(open(os.path.join(d, "system.pkl"), "rb"))
    n = patch_dcd(os.path.join(d, "traj.dcd"), os.path.join(work, "traj.dcd"), topo.getNumAtoms())
    with md.formats.DCDTrajectoryFile(os.path.join(work, "traj.dcd")) as fh:
        res = fh.read(stride=1)
    xyz = np.asarray(res[0], dtype=np.float32) * 0.1  # DCD is in Angstrom; mdtraj uses nm
    box = np.asarray(res[1], dtype=np.float32) * 0.1 if res[1] is not None else None
    top = md.Topology.from_openmm(topo)
    kwargs = {}
    if box is not None and len(box) == len(xyz):
        kwargs["unitcell_lengths"] = box
        kwargs["unitcell_angles"] = np.tile([90.0, 90.0, 90.0], (len(xyz), 1))
    traj = md.Trajectory(xyz, top, **kwargs)
    # DCD stores wrapped coordinates; make each molecule whole before contacts.
    try:
        traj.image_molecules(inplace=True)
    except Exception as exc:
        print("image_molecules failed:", exc, flush=True)
    return system, topo, traj, box, n


def residue_label(res):
    rid = getattr(res, "id", None)
    if rid is None:
        rid = getattr(res, "resSeq", "?")
    return f"{res.name}{rid}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--skip-ns", type=float, default=5.0)
    ap.add_argument("--end-ns", type=float, default=20.0)
    ap.add_argument("--stride", type=int, default=5)
    ap.add_argument("--raw-pdb", default=None,
                    help="reference PDB for restoring original residue numbering")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    import mdtraj as md
    system, topo, traj, box, nframe = read_traj(args.dir, args.out, args.skip_ns, args.end_ns, args.stride)
    atoms = list(topo.atoms())
    lig_idx = [a.index for a in atoms if a.residue.name == "LIG"]
    prot_idx = [a.index for a in atoms if a.residue.name not in
                ("LIG", "NAI", "HOH", "WAT", "SOL", "NA", "CL", "K", "NA+", "CL-", "K+")]
    if not lig_idx:
        raise SystemExit("no LIG residue")
    ca_idx = [a.index for a in atoms if a.residue.name != "NAI" and a.name == "CA"]

    # OpenMM nonbonded parameters.
    nb = None
    for f in system.getForces():
        if f.__class__.__name__ == "NonbondedForce":
            nb = f
            break
    if nb is None:
        raise SystemExit("no NonbondedForce")
    q = np.zeros(topo.getNumAtoms())
    sig = np.zeros(topo.getNumAtoms())
    eps = np.zeros(topo.getNumAtoms())
    for i in range(topo.getNumAtoms()):
        qi, si, ei = nb.getParticleParameters(i)
        q[i] = qi.value_in_unit(__import__("openmm").unit.elementary_charge)
        sig[i] = si.value_in_unit(__import__("openmm").unit.nanometer)
        eps[i] = ei.value_in_unit(__import__("openmm").unit.kilojoule_per_mole)

    # Protein residues and contact groups.
    res_atoms = {}
    for i in prot_idx:
        res_atoms.setdefault(atoms[i].residue, []).append(i)
    res_order = list(res_atoms)
    label_map = {}
    if args.raw_pdb:
        raw = []
        for line in open(args.raw_pdb, encoding="utf-8", errors="replace"):
            if line.startswith("ATOM") and line[21] == "A":
                k = (int(line[22:26]), line[17:20].strip())
                if not raw or raw[-1] != k:
                    raw.append(k)
        if len(raw) == len(res_order):
            for r, (seq, nm) in zip(res_order, raw):
                label_map[r] = f"{nm}{seq}"
        else:
            print("WARNING residue count mismatch", len(raw), len(res_order), flush=True)
    res_labels = [label_map.get(r, residue_label(r)) for r in res_order]
    res_ids = [i for i in range(len(res_order))]

    # Donor/acceptor lists with one attached H (N/O-H).
    hyd = {}
    for a, b in topo.bonds():
        aa, bb = atoms[a.index], atoms[b.index]
        if aa.element.symbol == "H":
            hyd.setdefault(bb.index, []).append(aa.index)
        elif bb.element.symbol == "H":
            hyd.setdefault(aa.index, []).append(bb.index)
    def donors(atoms_subset):
        out = []
        for i in atoms_subset:
            if atoms[i].element.symbol in ("N", "O") and hyd.get(i):
                out.append(i)
        return out
    def acceptors(atoms_subset):
        return [i for i in atoms_subset if atoms[i].element.symbol in ("N", "O")]
    lig_don = donors(lig_idx); lig_acc = acceptors(lig_idx)
    prot_don = donors(prot_idx); prot_acc = acceptors(prot_idx)

    start = int(args.skip_ns * 10)
    end = min(nframe, int(args.end_ns * 10) + 1)
    frames = list(range(start, end, args.stride))
    if not frames:
        raise SystemExit("no frames in window")

    contact_count = {r: 0 for r in res_order}
    hb_count = {r: 0 for r in res_order}
    hb_pairs = {}
    sasa_vals = []
    energy_sum = {r: 0.0 for r in res_order}
    energy_frames = 0

    for k, fi in enumerate(frames):
        u = traj[fi]
        pos = u.xyz[0].astype(np.float64)  # nm
        # Unwrap ligand relative to protein CA using the frame box.
        if box is not None and box.shape[0] > fi and np.all(box[fi] > 0):
            b = box[fi].astype(np.float64)
            pc = pos[ca_idx].mean(0)
            pos[lig_idx] -= np.round((pos[lig_idx].mean(0) - pc) / b) * b
        # ligand-protein heavy-atom contacts (<4 A)
        lp = pos[lig_idx][:, None, :]
        for r, idx in res_atoms.items():
            d = np.linalg.norm(lp - pos[idx][None, :, :], axis=2)
            if (d < 0.4).any():
                contact_count[r] += 1
        # polar contacts (D-A < 3.5 A, D-H-A > 120 deg)
        pairs = []
        for dset, aset, reverse in ((lig_don, prot_acc, False), (prot_don, lig_acc, True)):
            for di in dset:
                h = hyd.get(di, [])
                if not h:
                    continue
                for ai in aset:
                    if reverse:
                        dd = np.linalg.norm((pos[ai] - pos[di]) * 10.0)
                    else:
                        dd = np.linalg.norm((pos[di] - pos[ai]) * 10.0)
                    if dd > 3.5:
                        continue
                    hh = h[0]
                    v1 = (pos[hh] - pos[di]) * 10.0
                    v2 = (pos[ai] - pos[hh]) * 10.0
                    cang = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-9)
                    if np.degrees(np.arccos(np.clip(cang, -1, 1))) < 120:
                        continue
                    if reverse:
                        rr = atoms[di].residue
                        lig_atom, prot_atom = atoms[ai].name, atoms[di].name
                    else:
                        rr = atoms[ai].residue
                        lig_atom, prot_atom = atoms[di].name, atoms[ai].name
                    pairs.append((rr, lig_atom, prot_atom))
        for rr, dn, an in pairs:
            hb_count[rr] = hb_count.get(rr, 0) + 1
            key = (label_map.get(rr, residue_label(rr)), dn, an)
            hb_pairs[key] = hb_pairs.get(key, 0) + 1
        # ligand SASA in complex (atom mode; sum over ligand atoms)
        if k % 2 == 0:
            try:
                sasa = md.shrake_rupley(u, mode="atom", n_sphere_points=128)
                sasa_vals.append(float(sasa[0][lig_idx].sum()))
            except Exception:
                pass
        # per-residue gas-phase ligand-residue nonbonded energy
        for r, idx in res_atoms.items():
            d = np.linalg.norm(pos[lig_idx][:, None, :] - pos[idx][None, :, :], axis=2) * 10.0
            qi = q[lig_idx][:, None] * q[idx][None, :]
            si = 0.5 * (sig[lig_idx][:, None] + sig[idx][None, :]) * 10.0
            ei = np.sqrt(np.maximum(eps[lig_idx][:, None] * eps[idx][None, :], 0.0)) / 4.184
            coul = 332.0637 * qi / np.maximum(d, 0.1)
            lj = 4.0 * ei * ((si / np.maximum(d, 0.1)) ** 12 - (si / np.maximum(d, 0.1)) ** 6)
            energy_sum[r] += float((coul + lj).sum())
        energy_frames += 1
        if k % 10 == 0:
            print("frame", fi, "ns", fi * 0.1, flush=True)

    nf = len(frames)
    rows = []
    for r in res_order:
        rows.append(dict(residue=label_map.get(r, residue_label(r)), contact_frac=contact_count[r] / nf,
                         hbond_frac=hb_count.get(r, 0) / nf,
                         mean_nonbonded_kcal=energy_sum[r] / max(energy_frames, 1)))
    rows.sort(key=lambda x: x["mean_nonbonded_kcal"])
    with open(os.path.join(args.out, "per_residue.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["residue", "contact_frac", "hbond_frac", "mean_nonbonded_kcal"])
        w.writeheader(); w.writerows(rows)
    with open(os.path.join(args.out, "hbonds.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["residue", "ligand_atom", "protein_atom", "occupancy"])
        for (res, dn, an), c in sorted(hb_pairs.items(), key=lambda x: -x[1]):
            w.writerow([res, dn, an, c / nf])
    summary = dict(system=os.path.basename(os.path.normpath(args.dir)), frames=nf,
                   window_ns=[frames[0] * 0.1, frames[-1] * 0.1],
                   ligand_sasa_nm2_mean=float(np.mean(sasa_vals)) if sasa_vals else None,
                   ligand_sasa_nm2_sd=float(np.std(sasa_vals, ddof=1)) if len(sasa_vals) > 1 else None,
                   top_hotspots=rows[:12])
    json.dump(summary, open(os.path.join(args.out, "binding_mode.json"), "w"), indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

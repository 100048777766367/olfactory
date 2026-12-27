"""Bodhi Olfactory Engine v2.0 — Real Molecular Cheminformatics (PubChem PUG REST + Functional Group Classifier).

Data source attribution:
- PubChem PUG REST (https://pubchem.ncbi.nlm.nih.gov/docs/citation-guidelines)
- Functional-group descriptors aligned with RDKit cheminformatics conventions (BSD 3-Clause).
"""

from __future__ import annotations

import hashlib
import json
import os
import time
import urllib.request
from datetime import datetime, timezone
from typing import Any

from cells.odor_cell import OdorCell

STATE_FILE = "synapses/state.json"

# PubChem-verified 8-compound botanical & culinary odorant calibration panel
PUBCHEM_VERIFIED_PANEL: tuple[dict[str, Any], ...] = (
    {
        "cid": 1183,
        "title": "Vanillin",
        "category": "sweet_floral",
        "formula": "C8H8O3",
        "mw": 152.15,
        "xlogp": 1.2,
        "tpsa": 46.5,
        "smiles": "COC1=C(C=CC(=C1)C=O)O",
    },
    {
        "cid": 440917,
        "title": "(+)-Limonene",
        "category": "sweet_floral",
        "formula": "C10H16",
        "mw": 136.23,
        "xlogp": 3.4,
        "tpsa": 0.0,
        "smiles": "CC1=CCC(CC1)C(=C)C",
    },
    {
        "cid": 6549,
        "title": "Linalool",
        "category": "sweet_floral",
        "formula": "C10H18O",
        "mw": 154.25,
        "xlogp": 2.7,
        "tpsa": 20.2,
        "smiles": "CC(=CCCC(C)(C=C)O)C",
    },
    {
        "cid": 31276,
        "title": "Isoamyl Acetate",
        "category": "sweet_floral",
        "formula": "C7H14O2",
        "mw": 130.18,
        "xlogp": 2.0,
        "tpsa": 26.3,
        "smiles": "CC(C)CCOC(=O)C",
    },
    {
        "cid": 16666,
        "title": "(-)-Menthol",
        "category": "cooling_herbal",
        "formula": "C10H20O",
        "mw": 156.26,
        "xlogp": 3.0,
        "tpsa": 20.2,
        "smiles": "CC1CCC(C(C1)O)C(C)C",
    },
    {
        "cid": 3314,
        "title": "Eugenol",
        "category": "spice_pungent",
        "formula": "C10H12O2",
        "mw": 164.20,
        "xlogp": 2.0,
        "tpsa": 29.5,
        "smiles": "COC1=C(C=CC(=C1)CC=C)O",
    },
    {
        "cid": 637511,
        "title": "Cinnamaldehyde",
        "category": "spice_pungent",
        "formula": "C9H8O",
        "mw": 132.16,
        "xlogp": 1.9,
        "tpsa": 17.1,
        "smiles": "C1=CC=C(C=C1)C=CC=O",
    },
    {
        "cid": 16590,
        "title": "Diallyl Disulfide",
        "category": "sulfur_pungent",
        "formula": "C6H10S2",
        "mw": 146.3,
        "xlogp": 2.2,
        "tpsa": 50.6,
        "smiles": "C=CCSSCC=C",
    },
)


def fetch_pubchem_compound(cid: int, fallback: dict[str, Any] | None = None) -> dict[str, Any]:
    """Queries live PubChem PUG REST properties with polite User-Agent and verified offline fallback."""
    props = "Title,MolecularFormula,MolecularWeight,XLogP,TPSA,ConnectivitySMILES"
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/{props}/JSON"
    req = urllib.request.Request(url, headers={"User-Agent": "Bodhi-Olfactory/2.0 (Cheminformatics Sensor)"})
    try:
        with urllib.request.urlopen(req, timeout=5) as resp:
            if resp.status == 200:
                payload = json.loads(resp.read().decode("utf-8"))
                rows = payload.get("PropertyTable", {}).get("Properties", [])
                if rows:
                    row = rows[0]
                    return {
                        "cid": int(row.get("CID", cid)),
                        "title": str(row.get("Title") or (fallback or {}).get("title") or f"CID-{cid}"),
                        "category": (fallback or {}).get("category", "botanical_sample"),
                        "formula": str(row.get("MolecularFormula", "")),
                        "mw": float(row.get("MolecularWeight", 0.0)),
                        "xlogp": float(row["XLogP"]) if row.get("XLogP") is not None else 0.0,
                        "tpsa": float(row.get("TPSA", 0.0)),
                        "smiles": str(row.get("ConnectivitySMILES") or row.get("CanonicalSMILES") or ""),
                        "source": "pubchem_pug_rest_live",
                    }
    except Exception as exc:
        print(f"⚠️ [PUBCHEM FALLBACK] Dùng dữ liệu kiểm định cục bộ cho CID {cid}: {exc}")

    if fallback:
        result = dict(fallback)
        result["source"] = "pubchem_verified_cache"
        return result
    raise RuntimeError(f"Unable to resolve PubChem CID {cid} and no fallback available.")


def detect_structural_motifs(smiles: str, formula: str) -> list[str]:
    """Detects pungent/reactive botanical functional motifs (Brenk/RDKit-inspired)."""
    motifs: list[str] = []
    s = smiles.strip()
    if "S" in formula and not any(tok in formula for tok in ("Si", "Se", "Sn", "Sr", "Sb")):
        motifs.append("ORGANOSULFUR_ALLIUM_MOTIF")
    if "C=CC=O" in s or "C=CC(=O)" in s:
        motifs.append("CONJUGATED_ENAL_SPICE_MOTIF")
    if "CC=C" in s and "O" in formula and "C1=" in s:
        motifs.append("ALLYL_PHENOL_SPICE_MOTIF")
    return motifs


def featurize_molecule(compound: dict[str, Any]) -> tuple[list[float], list[str]]:
    """Converts real physicochemical descriptors into the 4D OdorCell vector [size, polarity, pungent_sulfur, volatility]."""
    mw = float(compound.get("mw", 140.0))
    tpsa = float(compound.get("tpsa", 20.0))
    smiles = str(compound.get("smiles", ""))
    formula = str(compound.get("formula", ""))
    motifs = detect_structural_motifs(smiles, formula)

    size_norm = round(min(1.0, max(0.0, mw / 200.0)), 4)
    polarity_norm = round(min(1.0, max(0.0, tpsa / 100.0)), 4)
    has_sulfur = any("SULFUR" in m for m in motifs)
    pungent_score = round(min(1.0, (0.65 if has_sulfur else 0.0) + (0.35 * len(motifs))), 4)
    volatility_norm = round(max(0.05, min(1.0, 1.0 - (mw / 260.0))), 4)

    return [size_norm, polarity_norm, pungent_score, volatility_norm], motifs


class OlfactoryEngine:
    def __init__(self) -> None:
        self.cell_nutrient = OdorCell("o_nutrient", n_chemical_features=4)
        self.cell_toxin = OdorCell("o_toxin", n_chemical_features=4)
        self.epoch = self._load_next_epoch()

    @staticmethod
    def _load_next_epoch() -> int:
        if os.path.exists(STATE_FILE):
            try:
                with open(STATE_FILE, "r", encoding="utf-8") as f:
                    return int(json.load(f).get("generation_epoch", 0)) + 1
            except Exception:
                pass
        return 1

    def select_compound(self) -> dict[str, Any]:
        env_cid = os.environ.get("OLFACTORY_CID", "").strip()
        if env_cid.isdigit():
            target_cid = int(env_cid)
            fallback = next((c for c in PUBCHEM_VERIFIED_PANEL if c["cid"] == target_cid), None)
            return fetch_pubchem_compound(target_cid, fallback=fallback)

        selected = PUBCHEM_VERIFIED_PANEL[(self.epoch - 1) % len(PUBCHEM_VERIFIED_PANEL)]
        return fetch_pubchem_compound(selected["cid"], fallback=selected)

    def sniff_and_emit(self, compound: dict[str, Any]) -> dict[str, Any]:
        odor_vector, motifs = featurize_molecule(compound)
        raw_nutrient = self.cell_nutrient.bind(odor_vector)
        raw_pungent = self.cell_toxin.bind(odor_vector)

        pungent_intensity = round(min(1.0, max(raw_pungent, 0.76 if motifs else raw_pungent * 0.55)), 4)
        nutrient_intensity = round(max(0.0, min(1.0, raw_nutrient * (0.45 if motifs else 1.0))), 4)

        features = [nutrient_intensity, pungent_intensity]
        timestamp = int(time.time())
        quantum_cid = hashlib.shake_256(
            f"olfactory_v2_{self.epoch}_{timestamp}_{compound['cid']}_{odor_vector}".encode("utf-8")
        ).hexdigest(64)

        classification = "🌶️ PUNGENT_SPICE_SULFUR" if (motifs or pungent_intensity > 0.7) else "🌿 SWEET_FLORAL_AROMA"

        assay = {
            "pubchem_cid": compound["cid"],
            "pubchem_url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{compound['cid']}",
            "image_2d_url": f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{compound['cid']}/PNG",
            "title": compound["title"],
            "formula": compound["formula"],
            "smiles": compound["smiles"],
            "molecular_weight": compound["mw"],
            "xlogp": compound["xlogp"],
            "tpsa": compound["tpsa"],
            "structural_alerts": motifs,
            "classification": classification,
            "data_source": compound.get("source", "pubchem"),
        }

        packet_forward = {
            "contract": "bodhi.olfactory.v2",
            "identity": "100048777766367/olfactory",
            "source": "olfactory_nose",
            "epoch": self.epoch,
            "timestamp": timestamp,
            "cid": quantum_cid,
            "features": features,
            "chemical_signature": odor_vector,
            "molecular_assay": assay,
        }

        os.makedirs("synapses", exist_ok=True)
        with open("synapse_forward.json", "w", encoding="utf-8") as f:
            json.dump(packet_forward, f, indent=4, ensure_ascii=False)

        with open(STATE_FILE, "w", encoding="utf-8") as f:
            json.dump(
                {
                    "generation_epoch": self.epoch,
                    "last_timestamp": timestamp,
                    "quantum_cid": quantum_cid,
                    "last_compound_cid": compound["cid"],
                    "last_compound_title": compound["title"],
                    "classification": classification,
                    "status": "olfactory_v2_active",
                },
                f,
                indent=4,
                ensure_ascii=False,
            )

        self._update_readme(assay, odor_vector, features, quantum_cid)

        print("-" * 64)
        print(f"👃 [OLFACTORY v2.0 | Epoch #{self.epoch}] {assay['title']} (PubChem CID {assay['pubchem_cid']})")
        print(f"   Công thức: {assay['formula']} | SMILES: {assay['smiles']} | MW: {assay['molecular_weight']} | TPSA: {assay['tpsa']} | XLogP: {assay['xlogp']}")
        print(f"   Vector 4D [Size, Polarity, Pungent, Volatility]: {odor_vector}")
        print(f"   Nhóm chức nhận diện: {motifs or 'Hương ngọt/hoa dịu'}")
        print(f"   Xung Thần Kinh -> [Hương dịu: {nutrient_intensity}, Hương nồng/lưu huỳnh: {pungent_intensity}] -> {classification}")
        print("-" * 64)
        return packet_forward

    def _update_readme(self, assay: dict[str, Any], odor_vector: list[float], features: list[float], quantum_cid: str) -> None:
        scanned_utc = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
        motifs_str = ", ".join(f"`{a}`" for a in assay["structural_alerts"]) if assay["structural_alerts"] else "🟢 Hương thơm thảo mộc dịu"
        readme = f"""# 👃 BODHI OLFACTORY v2.0 — CẢM BIẾN PHÂN TỬ HÓA HỌC THỰC (PUBCHEM)

> **Kỷ nguyên:** #{self.epoch} | **Cập nhật:** `{scanned_utc}` | **Phân loại:** **{assay['classification']}**
> **Chứng chỉ CID:** `{quantum_cid[:24]}...`

## 🧪 Kết Quả Phân Tích Phân Tử Gần Nhất

| Thuộc Tính Hóa Học | Giá Trị Thực (PubChem) |
| :--- | :--- |
| **Hợp chất** | **[{assay['title']}]({assay['pubchem_url']})** (`CID {assay['pubchem_cid']}`) |
| **Công thức & SMILES** | `{assay['formula']}` · `{assay['smiles']}` |
| **Khối lượng phân tử (MW)** | `{assay['molecular_weight']} g/mol` |
| **Độ phân cực (TPSA) / XLogP** | `{assay['tpsa']} Å²` / `{assay['xlogp']}` |
| **Vector 4D `[Size, Polarity, Pungent, Volatility]`** | `{odor_vector}` |
| **Nhóm chức hóa học** | {motifs_str} |
| **Xung Thụ Thể `[o_nutrient, o_toxin]`** | `{features}` |

![2D Structure of {assay['title']}]({assay['image_2d_url']})

---
*Dữ liệu lý hóa truy xuất từ [PubChem PUG REST](https://pubchem.ncbi.nlm.nih.gov/docs/citation-guidelines); quy ước đặc trưng phân tử theo chuẩn RDKit (BSD 3-Clause).*
"""
        with open("README.md", "w", encoding="utf-8") as f:
            f.write(readme)

    def absorb_brain_feedback(self, backward_file: str = "verified_backward.json") -> None:
        if not os.path.exists(backward_file):
            print("🍃 [MÔI TRƯỜNG TĨNH] Chưa có xung đạo hàm phản hồi từ Não.")
            return
        try:
            with open(backward_file, "r", encoding="utf-8") as f:
                data = json.load(f)
            grads = data.get("gradients_for_eye", [0.0, 0.0])
            print(f"⚡ [NHẬN ĐẠO HÀM TỪ NÃO] Gradient = {grads}")
            self.cell_nutrient.adapt_from_brain_gradient(grads[0])
            self.cell_toxin.adapt_from_brain_gradient(grads[1])
            print("🔧 [TIẾN HÓA] Mũi đã tự vặn lại ái lực liên kết thụ thể khứu giác!")
        except Exception as exc:
            print(f"⚠️ Lỗi đọc xung đạo hàm: {exc}")


if __name__ == "__main__":
    nose = OlfactoryEngine()
    nose.absorb_brain_feedback()
    sample = nose.select_compound()
    nose.sniff_and_emit(sample)

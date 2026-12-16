#!/usr/bin/env python3
from __future__ import annotations

import csv
import hashlib
import importlib.util
from pathlib import Path

import cv2
import numpy as np
from PIL import Image, ImageDraw


BASE = Path("/path/to/project")
SCRIPT_ROOT = BASE / "scripts"
RUN_ROOT = BASE / "runs/test/20260903_v4_phenocycler_xenium_all_core_registration_v0.1.0"
SLIDE_RUN = BASE / "runs/test/20260903_v4_phenocycler_xenium_slide_registration_v0.1.2"
CORE_TSV = SLIDE_RUN / "02_tables/CORE_MATCHES.tsv"
TRANSFORM_TSV = SLIDE_RUN / "02_tables/AFFINE_TRANSFORM.tsv"
HELPER_PATH = SCRIPT_ROOT / "V4PRJ2_PHENOCYCLER_XENIUM_NUCLEAR_AUDIT_v0.1.2.py"
PATCH_SIZE = 1536
PADDING = 192
XENIUM_PIXEL_UM = 0.2125
OVERLAY_MAX = 1200


def load_helper():
    spec = importlib.util.spec_from_file_location("nuclear_helper", HELPER_PATH)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def affine3(matrix2: np.ndarray) -> np.ndarray:
    return np.vstack([matrix2, [0.0, 0.0, 1.0]])


def map_points(matrix: np.ndarray, xy: np.ndarray) -> np.ndarray:
    hom = np.column_stack([xy, np.ones(len(xy))])
    return (matrix @ hom.T).T[:, :2]


def write_tsv(path: Path, rows) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def landmark_residuals(template: np.ndarray, moving: np.ndarray):
    scale = 0.5
    size = (max(64, int(template.shape[1] * scale)), max(64, int(template.shape[0] * scale)))
    t = cv2.resize(template, size, interpolation=cv2.INTER_AREA)
    m = cv2.resize(moving, size, interpolation=cv2.INTER_AREA)
    clahe = cv2.createCLAHE(clipLimit=2.0, tileGridSize=(8, 8))
    t = clahe.apply(t)
    m = clahe.apply(m)
    sift = cv2.SIFT_create(nfeatures=7000, contrastThreshold=0.02, edgeThreshold=12)
    kt, dt = sift.detectAndCompute(t, None)
    km, dm = sift.detectAndCompute(m, None)
    if dt is None or dm is None or len(dt) < 2 or len(dm) < 2:
        return np.array([], dtype=float), len(kt), len(km)
    matcher = cv2.BFMatcher(cv2.NORM_L2)
    candidates = matcher.knnMatch(dm, dt, k=2)
    residuals = []
    for pair in candidates:
        if len(pair) != 2 or pair[0].distance >= 0.72 * pair[1].distance:
            continue
        match = pair[0]
        p_m = np.array(km[match.queryIdx].pt)
        p_t = np.array(kt[match.trainIdx].pt)
        distance_full_px = float(np.linalg.norm(p_m - p_t) / scale)
        if distance_full_px <= 80.0:
            residuals.append(distance_full_px * XENIUM_PIXEL_UM)
    return np.asarray(residuals, dtype=float), len(kt), len(km)


def save_overlay(xenium: np.ndarray, refined: np.ndarray, title: str, path: Path) -> None:
    overlay = np.zeros((*xenium.shape, 3), dtype=np.uint8)
    overlay[..., 0] = refined
    overlay[..., 1] = xenium
    overlay[..., 2] = refined
    factor = min(1.0, OVERLAY_MAX / max(overlay.shape[:2]))
    if factor < 1.0:
        overlay = cv2.resize(overlay, None, fx=factor, fy=factor, interpolation=cv2.INTER_AREA)
    canvas = Image.fromarray(overlay)
    draw = ImageDraw.Draw(canvas)
    draw.rectangle((0, 0, min(canvas.width, 520), 28), fill=(0, 0, 0))
    draw.text((8, 7), title, fill=(255, 255, 255))
    canvas.save(path)


def contact_sheet(paths, destination: Path) -> None:
    images = [Image.open(path).convert("RGB") for path in paths]
    thumb_w, thumb_h, cols = 360, 360, 4
    rows = (len(images) + cols - 1) // cols
    sheet = Image.new("RGB", (cols * thumb_w, rows * thumb_h), "black")
    for index, image in enumerate(images):
        image.thumbnail((thumb_w, thumb_h))
        x = (index % cols) * thumb_w + (thumb_w - image.width) // 2
        y = (index // cols) * thumb_h + (thumb_h - image.height) // 2
        sheet.paste(image, (x, y))
    sheet.save(destination)


def main() -> None:
    cv2.setNumThreads(1)
    cv2.ocl.setUseOpenCL(False)
    if RUN_ROOT.exists():
        raise RuntimeError(f"Run root already exists: {RUN_ROOT}")
    for directory in ("00_input_audit", "01_core_overlays", "02_tables", "03_contact_sheets", "99_manifest"):
        (RUN_ROOT / directory).mkdir(parents=True, exist_ok=True)

    helper = load_helper()
    transforms_low = helper.read_transforms(TRANSFORM_TSV)
    transforms_full = {slide: helper.full_transform(matrix) for slide, matrix in transforms_low.items()}
    with CORE_TSV.open(encoding="utf-8") as handle:
        core_rows = [row for row in csv.DictReader(handle, delimiter="\t") if row["accepted"].lower() == "true"]

    provenance = [
        {"source": "core_matches", "path": str(CORE_TSV), "sha256": sha256(CORE_TSV)},
        {"source": "slide_transform", "path": str(TRANSFORM_TSV), "sha256": sha256(TRANSFORM_TSV)},
        {"source": "helper_script", "path": str(HELPER_PATH), "sha256": sha256(HELPER_PATH)},
    ]
    for slide, item in helper.INPUTS.items():
        provenance.extend([
            {"source": f"{slide}_qptiff", "path": str(item["qptiff"]), "sha256": sha256(item["qptiff"])},
            {"source": f"{slide}_xenium_dapi", "path": str(item["xenium_dapi"]), "sha256": sha256(item["xenium_dapi"])},
        ])

    records, matrices, overlay_paths = [], [], {slide: [] for slide in helper.INPUTS}
    for index, row in enumerate(core_rows, start=1):
        slide = row["slide_key"]
        core = int(row["xenium_component"])
        item = helper.INPUTS[slide]
        global_full = transforms_full[slide]
        xen_center_full = np.array([[float(row["xenium_x"]) * helper.XENIUM_LOWRES_FACTOR,
                                     float(row["xenium_y"]) * helper.XENIUM_LOWRES_FACTOR]])
        pheno_center = map_points(np.linalg.inv(global_full), xen_center_full)[0]
        px0 = int(round(pheno_center[0] - PATCH_SIZE / 2))
        py0 = int(round(pheno_center[1] - PATCH_SIZE / 2))
        pheno, pheno_shape, _ = helper.read_pheno_patch(item["qptiff"], px0, py0, PATCH_SIZE)

        corners = np.array([[px0, py0], [px0 + PATCH_SIZE, py0], [px0, py0 + PATCH_SIZE],
                            [px0 + PATCH_SIZE, py0 + PATCH_SIZE]], dtype=float)
        mapped = map_points(global_full, corners)
        xx0 = max(0, int(np.floor(mapped[:, 0].min())) - PADDING)
        yy0 = max(0, int(np.floor(mapped[:, 1].min())) - PADDING)
        xx1 = min(int(pheno_shape[0] * 100), int(np.ceil(mapped[:, 0].max())) + PADDING)
        yy1 = min(int(pheno_shape[0] * 100), int(np.ceil(mapped[:, 1].max())) + PADDING)
        xenium, xenium_shape, _ = helper.read_xenium_patch(item["xenium_dapi"], xx0, yy0, xx1, yy1)

        pheno8, xenium8 = helper.stretch(pheno), helper.stretch(xenium)
        global_patch = global_full.copy()
        global_patch[0, 2] += global_full[0, 0] * px0 + global_full[0, 1] * py0 - xx0
        global_patch[1, 2] += global_full[1, 0] * px0 + global_full[1, 1] * py0 - yy0
        warped = cv2.warpAffine(pheno8, global_patch[:2].astype(np.float32),
                                (xenium8.shape[1], xenium8.shape[0]), flags=cv2.INTER_LINEAR,
                                borderMode=cv2.BORDER_CONSTANT, borderValue=0)
        coverage = cv2.warpAffine(np.ones(pheno8.shape, np.uint8), global_patch[:2].astype(np.float32),
                                  (xenium8.shape[1], xenium8.shape[0]), flags=cv2.INTER_NEAREST,
                                  borderMode=cv2.BORDER_CONSTANT, borderValue=0) > 0
        valid0 = coverage & (xenium8 > 0) & (warped > 0)
        corr0 = float(np.corrcoef(xenium8[valid0], warped[valid0])[0, 1]) if valid0.sum() > 10000 else float("nan")

        local_scale = 0.25
        small_size = (int(xenium8.shape[1] * local_scale), int(xenium8.shape[0] * local_scale))
        template = cv2.resize(helper.ecc_normalize(xenium8), small_size, interpolation=cv2.INTER_AREA)
        moving = cv2.resize(helper.ecc_normalize(warped), small_size, interpolation=cv2.INTER_AREA)
        mask = cv2.resize((coverage * 255).astype(np.uint8), small_size, interpolation=cv2.INTER_NEAREST)
        local_small = np.eye(2, 3, dtype=np.float32)
        try:
            ecc, local_small = cv2.findTransformECC(template, moving, local_small, cv2.MOTION_AFFINE,
                                                    (cv2.TERM_CRITERIA_EPS | cv2.TERM_CRITERIA_COUNT, 700, 1e-7),
                                                    inputMask=mask, gaussFiltSize=5)
            ecc_status = "PASS"
        except cv2.error:
            ecc, ecc_status = float("nan"), "FAIL_RETAIN_GLOBAL"
        local_full = local_small.copy()
        local_full[:, 2] /= local_scale
        refined = cv2.warpAffine(warped, local_full, (xenium8.shape[1], xenium8.shape[0]),
                                 flags=cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP,
                                 borderMode=cv2.BORDER_CONSTANT, borderValue=0)
        refined_cov = cv2.warpAffine(coverage.astype(np.uint8), local_full,
                                     (xenium8.shape[1], xenium8.shape[0]),
                                     flags=cv2.INTER_NEAREST | cv2.WARP_INVERSE_MAP,
                                     borderMode=cv2.BORDER_CONSTANT, borderValue=0) > 0
        valid = refined_cov & (xenium8 > 0) & (refined > 0)
        corr = float(np.corrcoef(xenium8[valid], refined[valid])[0, 1]) if valid.sum() > 10000 else float("nan")
        residuals, keypoints_x, keypoints_p = landmark_residuals(xenium8, refined)
        median_um = float(np.median(residuals)) if residuals.size else float("nan")
        p95_um = float(np.percentile(residuals, 95)) if residuals.size else float("nan")

        correction = np.linalg.inv(affine3(local_full))
        singular = np.linalg.svd(correction[:2, :2], compute_uv=False)
        shear = float(abs(correction[0, 1]) + abs(correction[1, 0]))
        status = "LOCAL_REGISTRATION_CANDIDATE_PASS" if (
            ecc_status == "PASS" and corr >= 0.55 and residuals.size >= 40 and
            median_um <= 2.0 and p95_um <= 5.0 and singular.min() >= 0.97 and singular.max() <= 1.03 and shear <= 0.04
        ) else "LOCAL_REGISTRATION_REVIEW"

        total = np.array([[1, 0, xx0], [0, 1, yy0], [0, 0, 1]], dtype=float) @ correction @ affine3(global_patch) @ np.array([[1, 0, -px0], [0, 1, -py0], [0, 0, 1]], dtype=float)
        for r in range(3):
            matrices.append({"slide_key": slide, "xenium_component": core, "row": r,
                             "m0": total[r, 0], "m1": total[r, 1], "m2": total[r, 2]})
        title = f"{slide} Xenium component {core}: {status} corr={corr:.3f} med={median_um:.2f}um p95={p95_um:.2f}um"
        overlay_path = RUN_ROOT / "01_core_overlays" / f"CORE_OVERLAY_{slide}_XCOMP{core:02d}.png"
        save_overlay(xenium8, refined, title, overlay_path)
        overlay_paths[slide].append(overlay_path)
        records.append({
            "slide_key": slide, "xenium_component": core,
            "phenocycler_component": int(row["phenocycler_component"]),
            "selection_rule": "XENIUM_CORE_CENTER_DAPI_BLIND", "patch_size_pheno_px": PATCH_SIZE,
            "phenocycler_x0": px0, "phenocycler_y0": py0,
            "xenium_x0": xx0, "xenium_y0": yy0, "xenium_x1": xx1, "xenium_y1": yy1,
            "valid_overlap_pixels": int(valid.sum()), "correlation_initial": corr0,
            "correlation_refined": corr, "local_ecc": float(ecc), "local_ecc_status": ecc_status,
            "landmark_matches": int(residuals.size), "xenium_keypoints": keypoints_x,
            "phenocycler_keypoints": keypoints_p, "landmark_median_um": median_um,
            "landmark_p95_um": p95_um, "correction_scale_min": float(singular.min()),
            "correction_scale_max": float(singular.max()), "correction_shear_sum": shear,
            "status": status, "geometry_release": "FALSE",
        })
        print(f"{index}/{len(core_rows)}\t{slide}\tcore={core}\t{status}\tcorr={corr:.3f}\tmedian_um={median_um:.2f}\tp95_um={p95_um:.2f}", flush=True)

    write_tsv(RUN_ROOT / "00_input_audit/INPUT_PROVENANCE.tsv", provenance)
    write_tsv(RUN_ROOT / "02_tables/ALL_CORE_REGISTRATION_QC.tsv", records)
    write_tsv(RUN_ROOT / "02_tables/LOCAL_FULLRES_TRANSFORM.tsv", matrices)
    for slide, paths in overlay_paths.items():
        contact_sheet(paths, RUN_ROOT / "03_contact_sheets" / f"ALL_CORE_OVERLAYS_{slide}.jpg")
    pass_n = sum(row["status"] == "LOCAL_REGISTRATION_CANDIDATE_PASS" for row in records)
    (RUN_ROOT / "99_manifest/INTERPRETATION_BOUNDARY.txt").write_text(
        f"Central DAPI-blind local field audit for {len(records)} detected cores; {pass_n} candidate PASS. "
        "Geometry remains unreleased until visual review, polygon in-bounds QC and difficult-field sensitivity checks.\n",
        encoding="utf-8",
    )
    manifest = RUN_ROOT / "99_manifest/RESULT_MANIFEST.tsv"
    files = sorted(path for path in RUN_ROOT.rglob("*") if path.is_file() and path != manifest)
    with manifest.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["relative_path", "size_bytes", "sha256"])
        for path in files:
            writer.writerow([path.relative_to(RUN_ROOT), path.stat().st_size, sha256(path)])
    (RUN_ROOT / "99_manifest/COMPLETE.marker").write_text("ALL_CORE_LOCAL_REGISTRATION_AUDIT_COMPLETE\n", encoding="utf-8")


if __name__ == "__main__":
    main()

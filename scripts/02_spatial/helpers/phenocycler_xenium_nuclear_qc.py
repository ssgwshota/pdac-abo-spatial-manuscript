#!/usr/bin/env python3
from __future__ import annotations

import csv
import hashlib
from pathlib import Path

import cv2
import numpy as np
from PIL import Image
import tifffile
import zarr


RUN_ROOT = Path("/path/to/project/runs/test/20260903_v4_phenocycler_xenium_nuclear_audit_v0.1.2")
BASE = Path("/path/to/project")
LEGACY = Path("/path/to/legacy_raw_data")
TRANSFORM_TSV = BASE / "runs/test/20260903_v4_phenocycler_xenium_slide_registration_v0.1.2/02_tables/AFFINE_TRANSFORM.tsv"
INPUTS = {
    "0097832": {
        "qptiff": LEGACY / "260526_DrNakagawa_XeniumASTRA2K_0097832" / "260526_DrNakagawa_XeniumASTRA2K_0097832_Scan1.qptiff",
        "xenium_dapi": BASE / "data/output-XETG00502__0097832__Region_1__20260514__042542/morphology_focus/ch0000_dapi.ome.tif",
        "center_lowres": (606.0, 1314.0),
    },
    "0097870": {
        "qptiff": LEGACY / "260526_DrNakagawa_XeniumASTRA2K_0097870" / "260526_DrNakagawa_XeniumASTRA2K_0097870_Scan1.qptiff",
        "xenium_dapi": BASE / "data/output-XETG00502__0097870__Region_1__20260514__042542/morphology_focus/ch0000_dapi.ome.tif",
        "center_lowres": (620.0, 1335.0),
    },
}
PHENO_LOWRES_FACTOR = 32.0
XENIUM_LOWRES_FACTOR = 64.0
PHENO_PATCH_SIZE = 1536
XENIUM_PADDING = 192


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_transforms(path: Path):
    grouped = {}
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            grouped.setdefault(row["slide_key"], []).append(row)
    matrices = {}
    for slide, rows in grouped.items():
        rows = sorted(rows, key=lambda r: int(r["row"]))
        matrices[slide] = np.array([[float(r["m0"]), float(r["m1"]), float(r["m2"])] for r in rows])
    return matrices


def stretch(image: np.ndarray) -> np.ndarray:
    array = image.astype(np.float32)
    values = array[np.isfinite(array)]
    lo, hi = np.percentile(values, [0.5, 99.7])
    if hi <= lo:
        hi = lo + 1.0
    return np.clip((array - lo) * 255.0 / (hi - lo), 0, 255).astype(np.uint8)


def ecc_normalize(image: np.ndarray) -> np.ndarray:
    array = np.log1p(image.astype(np.float32))
    positive = array[array > 0]
    lo, hi = np.percentile(positive, [1.0, 99.5])
    array = np.clip((array - lo) / max(hi - lo, 1e-6), 0, 1)
    return cv2.GaussianBlur(array, (0, 0), 1.0)


def full_transform(lowres_matrix: np.ndarray) -> np.ndarray:
    pheno_to_low = np.diag([1.0 / PHENO_LOWRES_FACTOR, 1.0 / PHENO_LOWRES_FACTOR, 1.0])
    low_to_xenium = np.diag([XENIUM_LOWRES_FACTOR, XENIUM_LOWRES_FACTOR, 1.0])
    return low_to_xenium @ lowres_matrix @ pheno_to_low


def map_points(matrix: np.ndarray, xy: np.ndarray) -> np.ndarray:
    hom = np.column_stack([xy, np.ones(len(xy))])
    return (matrix @ hom.T).T[:, :2]


def read_pheno_patch(path: Path, x0: int, y0: int, size: int):
    with tifffile.TiffFile(path) as tif:
        store = tif.series[0].levels[0].pages[0].aszarr()
        try:
            source = zarr.open(store, mode="r")
            patch = np.asarray(source[y0:y0 + size, x0:x0 + size])
            return patch, tuple(source.shape), tuple(source.chunks)
        finally:
            store.close()


def read_xenium_patch(path: Path, x0: int, y0: int, x1: int, y1: int):
    with tifffile.TiffFile(path) as tif:
        store = tif.pages[0].aszarr()
        try:
            source = zarr.open(store, mode="r")
            patch = np.asarray(source[y0:y1, x0:x1])
            return patch, tuple(source.shape), tuple(source.chunks)
        finally:
            store.close()


def main() -> None:
    cv2.setNumThreads(1)
    cv2.ocl.setUseOpenCL(False)
    if RUN_ROOT.exists():
        raise RuntimeError(f"Run root already exists: {RUN_ROOT}")
    (RUN_ROOT / "00_input_audit").mkdir(parents=True)
    (RUN_ROOT / "01_fields").mkdir()
    (RUN_ROOT / "02_tables").mkdir()
    (RUN_ROOT / "99_manifest").mkdir()

    transforms = read_transforms(TRANSFORM_TSV)
    records = []
    provenance = [{"source": "slide_transform", "path": str(TRANSFORM_TSV), "sha256": sha256(TRANSFORM_TSV)}]
    for slide, item in INPUTS.items():
        for source in ("qptiff", "xenium_dapi"):
            path = item[source]
            if not path.is_file():
                raise FileNotFoundError(path)
            provenance.append({"source": f"{slide}_{source}", "path": str(path), "sha256": sha256(path)})

        center_x = int(round(item["center_lowres"][0] * PHENO_LOWRES_FACTOR))
        center_y = int(round(item["center_lowres"][1] * PHENO_LOWRES_FACTOR))
        half = PHENO_PATCH_SIZE // 2
        px0, py0 = center_x - half, center_y - half
        pheno, pheno_shape, pheno_chunks = read_pheno_patch(item["qptiff"], px0, py0, PHENO_PATCH_SIZE)

        matrix_full = full_transform(transforms[slide])
        corners = np.array([
            [px0, py0],
            [px0 + PHENO_PATCH_SIZE, py0],
            [px0, py0 + PHENO_PATCH_SIZE],
            [px0 + PHENO_PATCH_SIZE, py0 + PHENO_PATCH_SIZE],
        ], dtype=np.float64)
        mapped = map_points(matrix_full, corners)
        xx0 = int(np.floor(mapped[:, 0].min())) - XENIUM_PADDING
        yy0 = int(np.floor(mapped[:, 1].min())) - XENIUM_PADDING
        xx1 = int(np.ceil(mapped[:, 0].max())) + XENIUM_PADDING
        yy1 = int(np.ceil(mapped[:, 1].max())) + XENIUM_PADDING
        xx0, yy0 = max(xx0, 0), max(yy0, 0)
        xenium, xenium_shape, xenium_chunks = read_xenium_patch(item["xenium_dapi"], xx0, yy0, xx1, yy1)

        pheno8 = stretch(pheno)
        xenium8 = stretch(xenium)
        local = matrix_full.copy()
        local[0, 2] += matrix_full[0, 0] * px0 + matrix_full[0, 1] * py0 - xx0
        local[1, 2] += matrix_full[1, 0] * px0 + matrix_full[1, 1] * py0 - yy0
        local[0, 0:2] = matrix_full[0, 0:2]
        local[1, 0:2] = matrix_full[1, 0:2]
        warped = cv2.warpAffine(
            pheno8,
            local[:2].astype(np.float32),
            (xenium8.shape[1], xenium8.shape[0]),
            flags=cv2.INTER_LINEAR,
            borderMode=cv2.BORDER_CONSTANT,
            borderValue=0,
        )
        coverage = cv2.warpAffine(
            np.ones(pheno8.shape, dtype=np.uint8),
            local[:2].astype(np.float32),
            (xenium8.shape[1], xenium8.shape[0]),
            flags=cv2.INTER_NEAREST,
            borderMode=cv2.BORDER_CONSTANT,
            borderValue=0,
        ) > 0
        valid_initial = coverage & (xenium8 > 0) & (warped > 0)
        if valid_initial.sum() < 10000:
            raise RuntimeError(f"Insufficient overlap for {slide}: {valid_initial.sum()}")
        correlation_initial = float(np.corrcoef(
            xenium8[valid_initial].astype(float), warped[valid_initial].astype(float)
        )[0, 1])

        local_scale = 0.25
        small_size = (
            max(32, int(round(xenium8.shape[1] * local_scale))),
            max(32, int(round(xenium8.shape[0] * local_scale))),
        )
        template_small = cv2.resize(ecc_normalize(xenium8), small_size, interpolation=cv2.INTER_AREA)
        moving_small = cv2.resize(ecc_normalize(warped), small_size, interpolation=cv2.INTER_AREA)
        coverage_small = cv2.resize(
            (coverage.astype(np.uint8) * 255), small_size, interpolation=cv2.INTER_NEAREST
        )
        local_warp_small = np.eye(2, 3, dtype=np.float32)
        criteria = (cv2.TERM_CRITERIA_EPS | cv2.TERM_CRITERIA_COUNT, 600, 1e-7)
        local_ecc_status = "PASS"
        try:
            local_ecc, local_warp_small = cv2.findTransformECC(
                template_small,
                moving_small,
                local_warp_small,
                cv2.MOTION_AFFINE,
                criteria,
                inputMask=coverage_small,
                gaussFiltSize=5,
            )
        except cv2.error:
            local_ecc = float("nan")
            local_ecc_status = "FAIL_RETAIN_GLOBAL"
            local_warp_small = np.eye(2, 3, dtype=np.float32)
        local_warp_full = local_warp_small.copy()
        local_warp_full[:, 2] /= local_scale
        refined = cv2.warpAffine(
            warped,
            local_warp_full,
            (xenium8.shape[1], xenium8.shape[0]),
            flags=cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP,
            borderMode=cv2.BORDER_CONSTANT,
            borderValue=0,
        )
        refined_coverage = cv2.warpAffine(
            coverage.astype(np.uint8),
            local_warp_full,
            (xenium8.shape[1], xenium8.shape[0]),
            flags=cv2.INTER_NEAREST | cv2.WARP_INVERSE_MAP,
            borderMode=cv2.BORDER_CONSTANT,
            borderValue=0,
        ) > 0
        valid = refined_coverage & (xenium8 > 0) & (refined > 0)
        correlation = float(np.corrcoef(
            xenium8[valid].astype(float), refined[valid].astype(float)
        )[0, 1])

        overlay = np.zeros((*xenium8.shape, 3), dtype=np.uint8)
        overlay[..., 0] = refined
        overlay[..., 1] = xenium8
        overlay[..., 2] = refined
        Image.fromarray(pheno8).save(RUN_ROOT / "01_fields" / f"PHENOCYCLER_DAPI_FULLRES_{slide}.png")
        Image.fromarray(xenium8).save(RUN_ROOT / "01_fields" / f"XENIUM_DAPI_FULLRES_{slide}.png")
        Image.fromarray(overlay).save(RUN_ROOT / "01_fields" / f"NUCLEAR_OVERLAY_MAGENTA_PHENO_GREEN_XENIUM_{slide}.png")

        records.append({
            "slide_key": slide,
            "selection_rule": "DAPI_BLIND_COMPLETE_TISSUE_BORDER_CLEARANCE",
            "phenocycler_patch_x0": px0,
            "phenocycler_patch_y0": py0,
            "phenocycler_patch_size": PHENO_PATCH_SIZE,
            "xenium_patch_x0": xx0,
            "xenium_patch_y0": yy0,
            "xenium_patch_x1": xx1,
            "xenium_patch_y1": yy1,
            "phenocycler_source_shape": "x".join(map(str, pheno_shape)),
            "phenocycler_chunks": "x".join(map(str, pheno_chunks)),
            "xenium_source_shape": "x".join(map(str, xenium_shape)),
            "xenium_chunks": "x".join(map(str, xenium_chunks)),
            "valid_overlap_pixels": int(valid.sum()),
            "pixel_intensity_correlation_initial": correlation_initial,
            "local_ecc": local_ecc,
            "local_ecc_status": local_ecc_status,
            "local_warp_m00": float(local_warp_full[0, 0]),
            "local_warp_m01": float(local_warp_full[0, 1]),
            "local_warp_m02": float(local_warp_full[0, 2]),
            "local_warp_m10": float(local_warp_full[1, 0]),
            "local_warp_m11": float(local_warp_full[1, 1]),
            "local_warp_m12": float(local_warp_full[1, 2]),
            "pixel_intensity_correlation_refined": correlation,
            "same_section_status": "VISUAL_REVIEW_REQUIRED",
            "exact_cell_matching_release": "FALSE",
        })
        print(
            f"{slide}\tcorrelation_initial={correlation_initial:.4f}"
            f"\tcorrelation_refined={correlation:.4f}\tVISUAL_REVIEW_REQUIRED",
            flush=True,
        )

    def write_tsv(path: Path, rows):
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)

    write_tsv(RUN_ROOT / "00_input_audit" / "INPUT_PROVENANCE.tsv", provenance)
    write_tsv(RUN_ROOT / "02_tables" / "NUCLEAR_AUDIT.tsv", records)
    (RUN_ROOT / "99_manifest" / "INTERPRETATION_BOUNDARY.txt").write_text(
        "One DAPI-blind full-resolution field per slide for same-section visual audit. Exact-cell matching and biological release remain FALSE until independent review.\n",
        encoding="utf-8",
    )
    manifest = RUN_ROOT / "99_manifest" / "RESULT_MANIFEST.tsv"
    files = sorted(path for path in RUN_ROOT.rglob("*") if path.is_file() and path != manifest)
    with manifest.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["relative_path", "size_bytes", "sha256"])
        for path in files:
            writer.writerow([path.relative_to(RUN_ROOT), path.stat().st_size, sha256(path)])
    (RUN_ROOT / "99_manifest" / "COMPLETE.marker").write_text("NUCLEAR_AUDIT_FIELDS_COMPLETE\n", encoding="utf-8")
    print(f"RUN_ROOT={RUN_ROOT}", flush=True)


if __name__ == "__main__":
    main()

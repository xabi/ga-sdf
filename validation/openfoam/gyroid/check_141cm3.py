#!/usr/bin/env python3
"""Independent SI checks for one periodic 8 mm cell, not a whole circuit."""

import csv
import math
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read_targets():
    with (HERE / "targets_141cm3.csv").open(newline="") as stream:
        return {
            r["case"]: {k: float(v) for k, v in r.items() if k not in ("case", "side")}
            for r in csv.DictReader(stream)
        }


def metrics(target, *, volume, area, int_uz, int_uz_theta, wall_W, acceleration, storage_W=0.0):
    """Use time averages of integrals, not the average of instantaneous ratios."""
    if not all(
        math.isfinite(x) and x > 0
        for x in (volume, area, int_uz, int_uz_theta, wall_W, acceleration)
    ):
        raise ValueError("invalid geometry, flow, wall flux, deficit or driving force")
    if not math.isfinite(storage_W):
        raise ValueError("invalid thermal storage")
    pitch = target["pitch_m"]
    rho = target["rho_kg_m3"]
    rate = int_uz / pitch
    theta = int_uz_theta / int_uz
    source = int_uz * rho * target["cp_J_kgK"]  # imposed wall gradient 1 K/m
    h = wall_W / (area * theta)
    return dict(
        porosity=volume / pitch**3,
        area_m2=area,
        flow_m3_s=rate,
        Re=int_uz / volume * target["Dh_m"] / target["nu_m2_s"],
        dp_cell_Pa=acceleration * rho * pitch,
        theta_bulk_K=theta,
        source_W=source,
        wall_W=wall_W,
        storage_W=storage_W,
        h_W_m2K=h,
        Nu=h * target["Dh_m"] / target["k_W_mK"],
        flow_error=rate / target["flow_m3_s"] - 1,
        area_error=area / target["wet_m2"] - 1,
        porosity_error=volume / (pitch**3 * target["porosity"]) - 1,
        balance_error=(source - wall_W - storage_W) / source,
    )


def checks(result, target, *, z_min, z_max, y_plus_max=None, turbulent=False):
    """Report each failed diagnostic. Opposite patches have outward normals."""
    errors = {
        key: result[key] for key in ("area_error", "porosity_error", "balance_error", "flow_error")
    }
    limits = dict(area_error=0.01, porosity_error=0.01, balance_error=0.01, flow_error=0.005)
    q = target["flow_m3_s"]
    errors.update(
        z_min_error=-z_min / q - 1, z_max_error=z_max / q - 1, z_closure=(z_min + z_max) / q
    )
    limits.update(z_min_error=0.005, z_max_error=0.005, z_closure=0.001)
    failed = [key for key, x in errors.items() if not math.isfinite(x) or abs(x) >= limits[key]]
    if turbulent and (y_plus_max is None or not 0 < y_plus_max <= 1):
        failed.append("y_plus_max")
    return failed


def compare_windows(case, early, late):
    """Two equal-duration windows. Use signed, time-averaged SI integrals."""
    target = read_targets()[case]
    fields = ("volume", "area", "int_uz", "int_uz_theta", "wall_W", "acceleration", "storage_W")
    results = []
    failed = []
    for label, window in (("early", early), ("late", late)):
        r = metrics(target, **{k: window[k] for k in fields})
        results.append(r)
        problems = checks(
            r,
            target,
            z_min=window["z_min"],
            z_max=window["z_max"],
            turbulent=case != "laminar",
            y_plus_max=window.get("y_plus_max"),
        )
        failed.extend(f"{label}.{item}" for item in problems)
    whole = metrics(target, **{k: 0.5 * (early[k] + late[k]) for k in fields})
    for key in ("dp_cell_Pa", "h_W_m2K"):
        drift = abs(results[0][key] - results[1][key]) / whole[key]
        whole[f"{key}_drift"] = drift
        if drift >= 0.02:
            failed.append(f"{key}_drift")
    return dict(case=case, **whole, failed="|".join(failed))


def field_values(text, name="internalField", *, vector=False):
    """Parse ASCII OpenFOAM lists. Keep only the axial component of vectors."""
    kind = "vector" if vector else "scalar"
    match = re.search(rf"\b{name}\s+nonuniform\s+List<{kind}>\s+(\d+)\s*\((.*?)\)\s*;", text, re.S)
    if not match:
        raise ValueError(f"missing nonuniform {name} list ({kind})")
    values = match[2].replace("(", " ").replace(")", " ").split()
    components = 3 if vector else 1
    if len(values) != components * int(match[1]):
        raise ValueError(f"truncated {name} field")
    return [float(x) for x in values[components - 1 :: components]]


def periodic_patches(boundary):
    patches = dict(re.findall(r"(\w+)\s*\{([^{}]+)\}", boundary))
    names = {}
    for axis in "xyz":
        for side in ("Min", "Max"):
            key = axis + side
            matches = [
                p
                for p in patches
                if key in p and re.search(r"\btype\s+cyclic(?:AMI)?\s*;", patches[p])
            ]
            if len(matches) != 1:
                raise ValueError(f"expected a periodic patch for {key}")
            names[key] = matches[0]
        for left, right in (("Min", "Max"), ("Max", "Min")):
            block = patches[names[axis + left]]
            if not re.search(rf"\bneighbourPatch\s+{names[axis + right]}\s*;", block):
                raise ValueError(f"wrong periodic neighbour for {axis + left}")
    return names


def pair_gap(left, right, axis, pitch):
    """Matched cyclic faces have opposite winding and an arbitrary first vertex."""
    if len(left) != len(right):
        raise ValueError("different face counts on paired cyclic patches")
    worst = 0.0
    for a, b in zip(left, right):
        if len(a) != len(b):
            raise ValueError("different vertex counts on paired cyclic faces")
        translated = [tuple(x + pitch if i == axis else x for i, x in enumerate(v)) for v in a]
        gap = min(
            max(math.dist(x, b[(j - i) % len(b)]) for i, x in enumerate(translated))
            for j in range(len(b))
        )
        worst = max(worst, gap)
    return worst


def mesh_check(directory):
    """Recompute projected polygon areas and periodic-plane offsets from ASCII polyMesh."""
    target = read_targets()["hot"]
    mesh = directory / "constant/polyMesh"
    boundary = (mesh / "boundary").read_text()
    names = periodic_patches(boundary)
    points = [
        tuple(map(float, s.split()))
        for s in re.findall(r"^\(([^()\n]+)\)$", (mesh / "points").read_text(), re.M)
    ]
    faces = re.findall(r"^\d+\(([^()\n]+)\)$", (mesh / "faces").read_text(), re.M)

    def polygons(patch):
        body = re.search(rf"\b{patch}\s*\{{([^}}]*)\}}", boundary)[1]
        start, count = [
            int(re.search(key + r"\s+(\d+);", body)[1]) for key in ("startFace", "nFaces")
        ]
        if not count or start + count > len(faces):
            raise ValueError(f"invalid or truncated faces for {patch}")
        return [[points[int(i)] for i in f.split()] for f in faces[start : start + count]]

    def area(poly):
        edges = list(zip(poly, poly[1:] + poly[:1]))
        return 0.5 * math.hypot(
            *(
                math.fsum(a[i] * b[j] - a[j] * b[i] for a, b in edges)
                for i, j in ((1, 2), (2, 0), (0, 1))
            )
        )

    log = (directory / "log.checkMesh").read_text()
    volume = float(re.search(r"Total volume\s*=\s*(\S+)", log)[1].rstrip("."))
    pitch = target["pitch_m"]
    wet = math.fsum(map(area, polygons("gyroidWall")))
    result = dict(
        area_m2=wet,
        area_error=wet / target["wet_m2"] - 1,
        porosity=volume / pitch**3,
        porosity_error=volume / (pitch**3 * target["porosity"]) - 1,
    )
    failed = [key for key in ("area_error", "porosity_error") if abs(result[key]) >= 0.01]
    if "Mesh OK." not in log:
        failed.append("checkMesh")
    surfaces = {key: polygons(patch) for key, patch in names.items()}
    ami = bool(re.search(r"\btype\s+cyclicAMI\s*;", boundary))
    for key, surface in surfaces.items():
        plane = (-0.5 if key.endswith("Min") else 0.5) * pitch
        axis = "xyz".index(key[0])
        offset = max(abs(v[axis] - plane) for f in surface for v in f)
        result[key + "_offset_m"] = offset
        if ami and offset > 1e-6 * pitch:
            failed.append(key)
    if not ami:
        for axis, key in enumerate("xyz"):
            gap = pair_gap(surfaces[key + "Min"], surfaces[key + "Max"], axis, pitch)
            result[key + "_gap_m"] = gap
            if gap > 1e-6 * pitch:
                failed.append(key + "_gap")
    return dict(**result, failed="|".join(failed))


def patch_values(phi, patch):
    block = re.search(rf"\b{patch}\s*\{{([^}}]*)\}}", phi)
    if not block:
        raise ValueError(f"missing {patch} in phi")
    return field_values(block[1], "value")


def flux_defect(mesh, phi, temperature, pitch):
    """Local net outflow from reconstructed phi. The no-slip wall has zero flux."""

    def labels(name):
        body = (mesh / name).read_text().split("\n(\n", 1)[1].split("\n)", 1)[0]
        return list(map(int, body.split()))

    owner, neighbour = labels("owner"), labels("neighbour")
    defect = [0.0] * len(temperature)
    for i, j, rate in zip(owner[: len(neighbour)], neighbour, field_values(phi), strict=True):
        defect[i] += rate
        defect[j] -= rate
    boundary = (mesh / "boundary").read_text()
    patches = periodic_patches(boundary)
    for name in patches.values():
        block = re.search(rf"\b{name}\s*\{{([^}}]*)\}}", boundary)[1]
        start = int(re.search(r"startFace\s+(\d+);", block)[1])
        count = int(re.search(r"nFaces\s+(\d+);", block)[1])
        for i, rate in zip(owner[start : start + count], patch_values(phi, name), strict=True):
            defect[i] += rate
    q = math.fsum(patch_values(phi, patches["zMax"]))
    if q <= 0:
        raise ValueError("nonpositive axial rate")
    weighted = [a * b for a, b in zip(defect, temperature)]
    return dict(
        local_defect_l1=math.fsum(map(abs, defect)) / q,
        T_defect=math.fsum(weighted) / (pitch * q),
        T_defect_l1=math.fsum(map(abs, weighted)) / (pitch * q),
    )


def snapshot(case, directory, *, flow_only=False):
    """Check the final SIMPLE iterate and, when available, the previous saved iterate."""
    target = read_targets()[case]
    patches = periodic_patches((directory / "constant/polyMesh/boundary").read_text())
    log = (directory / "log.solve").read_text()
    if not re.search(r"^End\s*$", log, re.M):
        raise ValueError("solver has not finished")
    thermal = directory / "log.thermal"
    if not flow_only and thermal.is_file():
        extra = thermal.read_text()
        if not re.search(r"^End\s*$", extra, re.M):
            raise ValueError("thermal solve has not finished")
        if extra not in log:
            log += "\n" + extra
    # surfaceFieldValue prints the area once per fixed mesh. Avoid the
    # identically named entries for the zMin and zMax volume flux reports.
    areas = re.findall(
        r"surfaceFieldValue wallGradInt write:\s*"
        r"(?:total faces\s*=\s*\d+\s*)?total area\s*=\s*([0-9.eE+-]+)",
        log,
    )
    # Thermal post-processing can write a second Time block for each saved field.
    sections = {}
    for step, body in re.findall(r"^Time = (\S+)\s*\n(.*?)(?=^Time = |\Z)", log, re.M | re.S):
        sections[step] = sections.get(step, "") + "\n" + body
    steps = sorted(
        (s for s in sections if float(s) > 0 and (directory / s / "U").exists()), key=float
    )
    if not steps or float(steps[-1]) != max(map(float, sections)):
        raise ValueError("missing final reconstructed fields")
    latest = directory / steps[-1]
    v = field_values((latest / "V").read_text())
    if not flow_only:
        z = field_values((latest / "C").read_text(), vector=True)
    if not v or not all(math.isfinite(x) and x > 0 for x in v):
        raise ValueError("invalid cell volumes")

    def read_step(step):
        fields = directory / step
        u = field_values((fields / "U").read_text(), vector=True)
        int_uz = math.fsum(a * b for a, b in zip(u, v, strict=True))
        phi = (fields / "phi").read_text()
        z_min, z_max = (math.fsum(patch_values(phi, patches[key])) for key in ("zMin", "zMax"))

        def measure(pattern, text=sections[step]):
            matches = re.findall(pattern + r"\s*=\s*([-+.0-9eE]+)", text)
            if not matches:
                raise ValueError(f"missing measurement {pattern} at iteration {step}")
            return float(matches[-1])

        acceleration = measure("pressure gradient")
        if flow_only:
            pitch, rate = target["pitch_m"], target["flow_m3_s"]
            r = dict(
                dp_cell_Pa=acceleration * target["rho_kg_m3"] * pitch,
                flow_m3_s=int_uz / pitch,
                flow_error=int_uz / (pitch * rate) - 1,
                z_min=z_min,
                z_max=z_max,
                z_closure=(z_min + z_max) / rate,
            )
            failed = []
            if not math.isfinite(acceleration) or acceleration <= 0:
                failed.append("pressure")
            if not all(
                abs(err) < 0.005 for err in (r["flow_error"], -z_min / rate - 1, z_max / rate - 1)
            ):
                failed.append("flow")
            if not abs(r["z_closure"]) < 0.001:
                failed.append("z_closure")
            return r, failed
        t = field_values((fields / "T").read_text())
        int_uz_theta = math.fsum(a * b * (c - d) for a, b, c, d in zip(u, v, z, t, strict=True))
        # T has a jump +L across z. Its outward gradient is positive for heating.
        wall = sections[step].rsplit("surfaceFieldValue wallGradInt", 1)[-1]
        gradient = measure(r"areaNormalIntegrate\(gyroidWall\)\s+of\s+gradT", wall)
        r = metrics(
            target,
            volume=math.fsum(v),
            area=float(areas[-1]) if areas else measure("total area", wall),
            int_uz=int_uz,
            int_uz_theta=int_uz_theta,
            wall_W=target["k_W_mK"] * gradient,
            acceleration=acceleration,
        )
        sst = case != "laminar"
        yp = measure(r"patch gyroidWall y\+[^\n]*?max") if sst else None
        failed = checks(r, target, z_min=z_min, z_max=z_max, y_plus_max=yp, turbulent=sst)
        r["z_closure"] = (z_min + z_max) / target["flow_m3_s"]
        r["source_phi_W"] = target["rho_kg_m3"] * target["cp_J_kgK"] * target["pitch_m"] * z_max
        if r["source_phi_W"] <= 0:
            raise ValueError("nonpositive flow through zMax")
        r["balance_phi_error"] = 1 - r["wall_W"] / r["source_phi_W"]
        if abs(r["balance_phi_error"]) >= 0.01:
            failed.append("balance_phi_error")
        mesh = directory / "constant/polyMesh"
        if step == steps[-1] and (mesh / "owner").is_file():
            r.update(flux_defect(mesh, phi, t, target["pitch_m"]))
        return dict(**r, z_min=z_min, z_max=z_max, y_plus_max=yp), failed

    final, failed = read_step(steps[-1])
    if len(steps) >= 2:
        previous, problems = read_step(steps[-2])
        failed.extend("previous." + k for k in problems)
        for key in ("dp_cell_Pa",) if flow_only else ("dp_cell_Pa", "h_W_m2K"):
            drift = abs(previous[key] / final[key] - 1) if final[key] else math.inf
            final[key + "_drift"] = drift
            if drift >= 0.02:
                failed.append(key + "_drift")
    return dict(
        case=case,
        scope="flow" if flow_only else "flow_heat",
        iteration=steps[-1],
        **final,
        drift="two_snapshots" if len(steps) >= 2 else "unassessed",
        failed="|".join(failed),
    )


def main():
    import argparse
    import sys

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["mesh", *read_targets()])
    parser.add_argument(
        "--flow-only", action="store_true", help="check steady U, V, phi and pressure only"
    )
    parser.add_argument("path", type=Path, help="steady case directory or two-window CSV")
    args = parser.parse_args()
    if args.flow_only and (args.case == "mesh" or not args.path.is_dir()):
        parser.error("--flow-only requires a steady flow case directory")
    try:
        if args.case == "mesh":
            row = mesh_check(args.path)
        elif args.path.is_dir():
            row = snapshot(args.case, args.path, flow_only=args.flow_only)
        else:
            with args.path.open(newline="") as stream:
                windows = [
                    {key: float(value) for key, value in row.items() if value}
                    for row in csv.DictReader(stream)
                ]
            if len(windows) != 2:
                parser.error("expected two equal windows")
            row = compare_windows(args.case, *windows)
    except (OSError, ValueError, KeyError) as err:
        parser.error(f"invalid or missing measurement: {err}")
    writer = csv.DictWriter(sys.stdout, fieldnames=row)
    writer.writeheader()
    writer.writerow(row)
    return int(bool(row["failed"]))


if __name__ == "__main__":
    raise SystemExit(main())

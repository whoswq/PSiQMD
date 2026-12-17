"""Frozen opendf data plus independent pair, signed-mode and strain checks."""
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from numpy.linalg import det, inv, norm
from numpy.testing import assert_allclose

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
GUIDE = ROOT / "docs/modules/pimd/doc_guide/examples/fluids"
OLD = json.loads((HERE / "opendf.json").read_text())
ANG = 0.529177210544
KCAL = 627.50947406289746
PI = math.pi
WATER = ("spcfw", "qspcfw", "qtip4pf")


def evaluate(model, points, failure=False):
    data = json.dumps([dict(model=model, points=points)])
    out = subprocess.check_output([sys.argv[1]], text=True, input=data, cwd=ROOT)
    result, = json.loads(out)
    assert ("error" in result) == failure, (model, result.get("error"))
    return result


def example(name):
    return json.loads((GUIDE / (name + ".json")).read_text())["model"]


def point(x, h, reset=False):
    return dict(position=x.ravel().tolist(), cell=h.ravel().tolist(), reset=reset)


def angle(a, b):
    return math.acos(a @ b / (norm(a) * norm(b)))


def water(name, x, h, short_range=False):
    # Work directly in the parameter files' kcal/mol and Angstrom units.
    x, h = x * ANG, h * ANG
    tip = name == "qtip4pf"
    if tip:
        r0, theta, bend, q, gamma = 0.9419, 107.4, 87.85, .5564, .73612
        sigma, eps, rc, alpha, kmax = 3.1589, .1852, 9., .35, 7
    elif name == "qspcfw":
        r0, theta, bend, q, gamma = 1., 112., 75.9, .42, 1.
        sigma, eps, rc, alpha, kmax = 3.165492, .1554252, 9., .4, 10
    else:
        r0, theta, bend, q, gamma = 1.012, 113.24, 75.9, .41, 1.
        sigma, eps, rc, alpha, kmax = 3.165492, .1554253, 10., .25, 6
    if short_range:
        rc, kmax = 4., 0
    sites = x.copy()
    energy = 0.
    for i in range(0, len(x), 3):
        a, b = x[i+1:i+3] - x[i]
        sites[i] += (1 - gamma) * (a + b) / 2
        energy += .5 * bend * (angle(a, b) - math.radians(theta))**2
        for v in (a, b):
            dr = norm(v) - r0
            z = 2.287 * dr
            energy += 116.09 * (z*z - z**3 + 7*z**4/12) if tip else .5 * 1059.162 * dr**2
    n = len(x) // 3
    for a, b in itertools.combinations(x[::3], 2):
        r = norm(a - b)
        if r < rc:
            energy += 4 * eps * ((sigma/r)**12 - (sigma/r)**6)
    energy += 8 * PI * n**2 * eps * sigma**3 / det(h) * ((sigma/rc)**9/9 - (sigma/rc)**3/3)
    charges = np.tile([-2*q, q, q], n)
    electro = -alpha / math.sqrt(PI) * (charges @ charges)
    for i, j in itertools.combinations(range(len(x)), 2):
        r = norm(sites[i] - sites[j])
        if i // 3 == j // 3:
            electro -= charges[i] * charges[j] * math.erf(alpha*r) / r
        elif r < rc:
            electro += charges[i] * charges[j] * math.erfc(alpha*r) / r
    # Explicit complex sum over both signs, with no half-space symmetry.
    modes = np.mgrid[(-kmax):(kmax+1), (-kmax):(kmax+1), (-kmax):(kmax+1)].reshape(3, -1).T
    k = 2 * PI * modes[modes.any(axis=1)] @ inv(h)
    k2 = (k*k).sum(axis=1)
    rho = np.exp(1j * (k @ sites.T)) @ charges
    electro += 2 * PI / det(h) * np.sum(np.exp(-k2 / (4 * alpha**2)) / k2 * abs(rho)**2)
    return (energy + 332.0636 * electro) / KCAL


def pair(name, x, h, tail=True, repulsive=True):
    n = len(x)
    if name == "sg":
        omitted = -2 * PI * n**2 * 12.14 / (3 * 16**3)
    elif name == "hard":
        omitted = 8 * PI * n**2 * (repulsive / (9 * 8**9) - 1 / (3 * 8**3))
    else:
        omitted = -8 * PI * n**2 * (2/8 + 2/6 + 2*math.log(6/8)) / 2**3
    energy = omitted / det(h) if tail else 0
    for a, b in itertools.combinations(x, 2):
        r = norm(a - b)
        if name == "sg" and r < 16:
            energy += math.exp(1.713 - 1.5671*r - .00993*r*r) + math.exp(-max(8.32/r-1, 0)**2) * (
                -12.14/r**6 - 215.2/r**8 + 143.1/r**9 - 4813.9/r**10)
        elif name != "sg" and r < 8:
            t = max(0, (r-6)/2) if name == "lj" else 0
            energy += 4 * (r**-12 - r**-6) * (1 - 3*t*t + 2*t**3)
    return energy


def finite_difference(model, energy, x, h):
    result = evaluate(model, [point(x, h)])["points"][0]
    assert_allclose(result["energy"], energy(x, h), atol=1e-11, rtol=1e-10)
    for step in (1e-5, 5e-6):
        g = [(energy(x + dx, h) - energy(x - dx, h))/(2*step)
             for dx in (step * np.eye(x.size)).reshape(x.size, -1, 3)]
        assert_allclose(result["gradient"], g, atol=1e-7, rtol=1e-6)
        d = []
        for strain in (step * np.eye(9)).reshape(9, 3, 3):
            def affine(f):
                return energy(x @ f.T, f @ h)
            d.append((affine(np.eye(3)+strain) - affine(np.eye(3)-strain))/(2*step))
        assert_allclose(result["virial"], d, atol=1e-7, rtol=1e-5)


def check_model(name):
    old = OLD[name]
    length = OLD["au_2_ang"] / ANG if name in WATER else 1.
    scale = OLD["au_2_kcal"] / KCAL if name in WATER else 1.
    h = np.reshape(old["box"], (3, 3)) * length
    x = np.reshape(old["position"], (-1, 3)) * length
    if name in WATER:
        model = example(name)
        energy = water
    else:
        model = dict(type="sg" if name == "sg" else "lj", natom=3, cell=old["box"], mass=3674 if name == "sg" else 1)
        if name != "sg":
            model.update(r_cutoff=8, soft_cutoff=6, hard_cutoff=name == "hard")
        energy = pair
    tilt = h.copy()
    tilt[0, 1], tilt[2, 0] = 1.1, -.6
    finite_difference(model, lambda r, box: energy(name, r, box), x, tilt)
    shifted = x.copy()
    shifted[1] += h[:, 0] - 2 * h[:, 2]
    rotation = np.array([[.6, -.8, 0], [.8, .6, 0], [0, 0, 1.]])
    result = evaluate(model, [point(x, h), point(shifted, h), point(x @ rotation.T, rotation @ h),
                              point(x, h, True)])
    for i, out in enumerate(result["points"]):
        rot = rotation if i == 2 else np.eye(3)
        assert_allclose(out["energy"], old["energy"] * scale, rtol=1e-12, atol=1e-12)
        assert_allclose(np.reshape(out["gradient"], (-1, 3)), np.reshape(old["gradient"], (-1, 3)) @ rot.T
                        * scale / length, rtol=1e-12, atol=1e-12)
        mechanical = np.reshape(out["virial"], (3, 3)) - np.eye(3) * result["coefficient"] / det(h)
        assert_allclose(mechanical, rot @ np.reshape(old["virial"], (3, 3)) @ rot.T * scale,
                        rtol=1e-12, atol=1e-12)
    evaluate(model, [point(x, .4*h)], failure=True)
    if name in WATER:
        mesh = dict(model, electrostatics_backend="pme", helpme_grid_a=64, helpme_grid_b=64,
                    helpme_grid_c=64, helpme_spline_order=8)
        enabled = sys.argv[2] == "1"
        run = evaluate(mesh, [point(x, h)], failure=not enabled)
        if enabled:
            for field, expected in result["points"][0].items():
                assert_allclose(run["points"][0][field], expected, atol=1e-8, rtol=1e-6)
        return
    evaluate(model, [point(np.zeros_like(x), h)], failure=True)
    radii = [8.32, 16] if name == "sg" else [6, 8]
    # Include a list rebuild and a pair crossing the cutoff within the skin.
    points = [np.array([[0, 0, 0], [r+dx, 0, 0]]) for r in radii for dx in (-.01, 0, .01, -.01)]
    for tail in (False, True):
        opts = dict(model, natom=2, tail_correction=tail)
        if name == "hard":
            opts["hard_cutoff_include_repulsive_tail"] = False
        run = evaluate(opts, [point(p, h) for p in points])
        if not tail:
            assert run["coefficient"] == 0
        for p, out in zip(points, run["points"]):
            assert_allclose(out["energy"], pair(name, p, h, tail, False), atol=1e-15, rtol=1e-12)


def radial(name, r):
    """Differentiate the selected smooth branch by complex step, in atomic units."""
    z = complex(r, 1e-20)
    if name == "sg":
        if r >= 16:
            return 0., 0.
        damping = np.exp(-(8.32/z - 1)**2) if r < 8.32 else 1.
        value = np.exp(1.713 - 1.5671*z - .00993*z*z) + damping * (
            -12.14/z**6 - 215.2/z**8 + 143.1/z**9 - 4813.9/z**10)
    elif name == "ne":
        t = z * ANG / .529177
        value = (148.735474*np.exp(-2.3520917*t) + 37497.54/t**12
                 - 5160.348/t**10 - 8.3724779/t**8 - 6.8028878/t**6)
    else:
        if r >= 4:
            return 0., 0.
        value = 4*1.7*((1.1/z)**12 - (1.1/z)**6)
        if name == "lj" and r > 3:
            value *= (4-z)**2 * (1+2*(z-3))
    return value.real, value.imag / z.imag


def isolated_pair(out, r, reference):
    energy, slope = reference
    g = np.zeros(len(out["gradient"]))
    g[0], g[3] = -slope, slope
    for key, expected in (("energy", energy), ("gradient", g),
                          ("virial", np.diag([r*slope, 0, 0]).ravel())):
        assert_allclose(out[key], expected, atol=2e-16, rtol=2e-12, err_msg=f"{key} at r={r}")


def radial_boundaries(name):
    # opendf LJPairKernel and SGPairKernel, through the full neighbor list.
    h = np.eye(3) * 40
    model = dict(type="sg" if name == "sg" else "lj", natom=2, cell=h.ravel().tolist(),
                 mass=1., tail_correction=False)
    if name == "sg":
        edges, interior = (8.32, 16.), 5.
    else:
        model.update(epsilon=1.7, sigma=1.1, hard_cutoff=name == "hard", soft_cutoff=3., r_cutoff=4.)
        edges, interior = (3., 4.), 3.5
    radii = [r for a in edges for r in (a-.01, np.nextafter(a, 0.), a, np.nextafter(a, np.inf), a+.01)]
    steps = (.01, .005, .0025)
    center = len(radii)
    radii += [interior] + [interior + sign*step for step in steps for sign in (1, -1)]
    points = [point(np.array([[0., 0., 0.], [r, 0., 0.]]), h) for r in radii]
    values = evaluate(model, points)["points"]
    for r, out in zip(radii, values):
        isolated_pair(out, r, radial(name, r))
    # Never straddle the switch or a hard cutoff with a centered difference.
    errors = []
    displaced = values[center+1:]
    for step, plus, minus in zip(steps, displaced[::2], displaced[1::2]):
        fd = (plus["energy"] - minus["energy"]) / (2*step)
        errors.append(abs(fd - values[center]["gradient"][3]))
    ratios = np.array(errors[1:]) / errors[:-1]
    assert np.all((ratios > .23) & (ratios < .27)), (name, errors)


def neon_limits(model, h, cutoff, x, base):
    # Keep the 214 coincident spectators outside both cutoff spheres. Use the
    # resolved binary64 cutoff after checking its physical length independently.
    assert_allclose(cutoff * ANG, 2.5 * 2.83834, atol=0, rtol=1e-15)
    sites = np.zeros_like(x)
    sites[2:, 1] = h[1, 1]/2
    radii = (np.nextafter(cutoff, 0.), cutoff, np.nextafter(cutoff, np.inf), 0.)
    points = []
    for r in radii:
        sites[1, 0] = r
        points.append(point(sites, h))
    for r, out in zip(radii, evaluate(model, points)["points"]):
        isolated_pair(out, r, radial("ne", r) if 0 < r < cutoff else (0., 0.))

    shifted = x.copy()
    shifted[::2] += h[:, 0]
    shifted[1::2] -= h[:, 1]
    moved = evaluate(model, [point(shifted, h), point(x[::-1], h)])["points"]
    for out, order in zip(moved, (1, -1)):
        for field in ("energy", "virial"):
            assert_allclose(out[field], base[field], atol=1e-12, rtol=1e-12)
        assert_allclose(np.reshape(out["gradient"], (-1, 3))[::order],
                        np.reshape(base["gradient"], (-1, 3)), atol=1e-12, rtol=1e-12)
    for k in (0, 7, 99):
        errors = []
        for step in (.02, .01, .005):
            delta = np.zeros_like(x)
            delta.flat[k] = step
            plus, minus = evaluate(model, [point(x+delta, h), point(x-delta, h)])["points"]
            fd = (plus["energy"] - minus["energy"]) / (2*step)
            errors.append(abs(fd - base["gradient"][k]))
        assert max(errors) < 2e-8 and errors[2] < .4*errors[0] + 5e-12, (k, errors)


def neon():
    model = example("liquidne")
    data = evaluate(model, [])
    h = np.reshape(data["cell"], (3, 3))
    scale = OLD["au_2_ang"] / ANG
    assert_allclose(h, np.eye(3) * (216 * 3.349339e-26 / 1224)**(1/3) / 5.29177210544e-11, rtol=1e-14)
    expected = np.indices((6, 6, 6))[::-1].reshape(3, -1).T * h[0, 0] / 6
    assert_allclose(data["position"], expected.ravel(), rtol=1e-14)
    x = expected + .012 * scale * np.sin(.71*np.arange(1, 649)).reshape(-1, 3)
    out = evaluate(model, [point(x, h)])["points"][0]
    neon_limits(model, h, data["cutoff"], x, out)
    assert_allclose(out["energy"], OLD["ne"]["energy"], atol=1e-12, rtol=1e-12)
    assert_allclose(out["gradient"], np.array(OLD["ne"]["gradient"])/scale, atol=1e-12, rtol=1e-12)
    i, j = np.triu_indices(216, 1)
    dx = x[i] - x[j]
    dx -= np.rint(dx / h[0, 0]) * h[0, 0]
    r = norm(dx, axis=1)
    mask = r < 2.5 * 2.83834 / ANG
    dx, r = dx[mask], r[mask]
    t = r * ANG / .529177
    slope = -148.735474 * 2.3520917 * np.exp(-2.3520917*t)
    for power, c in ((12, 37497.54), (10, -5160.348), (8, -8.3724779), (6, -6.8028878)):
        slope -= power * c / t**(power + 1)
    assert_allclose(out["virial"], (dx.T @ ((slope*t/r**2)[:, None]*dx)).ravel(), atol=1e-12, rtol=1e-12)
    evaluate(dict(model, natom=215), [], failure=True)


def units_and_inputs():
    model = dict(type="lj", natom=2, mass="1 amu", epsilon="1 kcal/mol", sigma="1 angstrom",
                 density="0.001 g/cm^3", r_cutoff="3 angstrom", soft_cutoff="2.75 angstrom")
    data = evaluate(model, [{}])
    mass = 1 / 5.485799090441e-4
    edge = (2 * mass * 9.1093837139e-31)**(1/3) / 5.29177210544e-11
    assert_allclose(data["cell"], (np.eye(3)*edge).ravel(), rtol=1e-14)
    assert_allclose(data["mass"], mass, rtol=1e-14)
    explicit = dict(model, cell=dict(values=(np.eye(3)*edge*ANG).ravel().tolist(), unit="Å"),
                    epsilon=1/KCAL, sigma=1/ANG, mass=mass, soft_cutoff=2.75/ANG, r_cutoff=3/ANG)
    evaluate(explicit, [], failure=True)
    del explicit["density"]
    assert_allclose(evaluate(explicit, [{}])["points"][0]["energy"], data["points"][0]["energy"],
                    rtol=1e-12, atol=1e-18)
    for invalid in (dict(epsilon="1 fs"), dict(density="1 K"), dict(soft_cutoff="3 angstrom"),
                    dict(natom=0), dict(neighbor_skin=-1), dict(mass=0), dict(type="water")):
        evaluate(dict(model, **invalid), [], failure=True)
    # The missing attraction approaches the hard attractive tail as the switch narrows.
    narrow = dict(explicit, r_cutoff=3, soft_cutoff=3-1.e-10, epsilon=1, sigma=1)
    u = evaluate(narrow, [{}])["points"][0]["energy"]
    assert_allclose(u, -8*PI*4/(3*3**3*edge**3), rtol=1e-10, atol=0)


def moving_box():
    # Compare a warm row cache with a cold list for small and large box changes.
    for key in ("lj", "sg", "liquidne", "qspcfw", "qtip4pf"):
        model = example(key)
        data = evaluate(model, [])
        h = np.reshape(data["cell"], (3, 3))
        x = np.reshape(data["position"], (-1, 3))
        points = []
        for i, scale in enumerate((1., .9999, .9998, .9997, 1.04, 1.0399, 1.)):
            cell = h.copy()
            cell[0, 0] *= scale
            r = x.copy()
            r[:, 0] *= scale
            r += .002 * np.sin(np.arange(r.size).reshape(r.shape) + i)
            points.append(point(r, cell))
        warm = evaluate(model, points)["points"]
        cold = evaluate(model, [dict(t, reset=True) for t in points])["points"]
        for a, b in zip(warm, cold):
            for field in ("energy", "gradient", "virial"):
                assert_allclose(a[field], b[field], atol=1e-11, rtol=1e-11, err_msg=key + " " + field)


def water_cutoff():
    spc = example("spcfw")
    # The legacy 20 angstrom SPC/Fw box has an open 10 angstrom cutoff.
    h = np.eye(3) * (20 / ANG)
    evaluate(spc, [dict(cell=h.ravel().tolist())])
    h[0, 0] -= 1e-6
    evaluate(spc, [dict(cell=h.ravel().tolist())], failure=True)
    model = example("qtip4pf")
    data = evaluate(model, [])
    h = np.reshape(data["cell"], (3, 3))
    x = np.reshape(data["position"], (-1, 3))
    points = []
    for distance in (8.99, 9.01, 8.99, 10.1, 8.995):
        y = x.copy()
        y[3:] += np.array([distance/ANG, 0, 0]) - y[3]
        points.append(y)
    run = evaluate(model, [point(y, h) for y in points])
    for y, out in zip(points, run["points"]):
        assert_allclose(out["energy"], water("qtip4pf", y, h), atol=1e-11, rtol=1e-10)


def water_charge_neighbors():
    # Short real-space range isolates intermolecular charge pairs outside the
    # oxygen list. At 4.27 A the two q-TIP4P/F M sites are only 3.95 A apart.
    h = np.eye(3) * (20 / ANG)
    with tempfile.TemporaryDirectory() as tmp:
        settings = Path(tmp) / "short.parm"
        for name in WATER:
            model = example(name)
            base = (ROOT / model["input_parm"]).read_text() if "input_parm" in model else ""
            settings.write_text(base + "\nrcut 4.0\nskin 0.25\nkmax 0\n")
            model["input_parm"] = str(settings)
            separation = 4.27 if name == "qtip4pf" else 5.5
            a = np.array([[0., 0., 0.], [1.2, 0., 0.], [0., 1., 0.]])
            b = a * [-1, 1, 1] + [separation, 0., 0.]
            x = np.vstack((a, b)) / ANG
            finite_difference(model, lambda r, box: water(name, r, box, short_range=True), x, h)


def invalid_water_inputs():
    model = example("spcfw")
    data = evaluate(model, [])
    x = np.reshape(data["position"], (-1, 3))
    x[1] = x[0] + [1., 0., 0.]
    x[2] = x[0] - [1., 0., 0.]
    evaluate(model, [point(x, np.array(data["cell"]))], failure=True)
    with tempfile.TemporaryDirectory() as tmp:
        bad = Path(tmp) / "invalid"
        bad.write_text("alpha 1e-200\n")
        evaluate(dict(example("spcfw"), input_parm=str(bad)), [dict()], failure=True)
        bad.write_text("q_H 1\n")
        evaluate(dict(example("spcfw"), input_parm=str(bad)), [], failure=True)
        bad.write_text((GUIDE / "water.xyz").read_text().replace("H ", "O ", 1))
        evaluate(dict(example("qtip4pf"), input_xyz=str(bad)), [], failure=True)


if __name__ == "__main__":
    for key in ("lj", "hard", "sg", *WATER):
        check_model(key)
    for key in ("lj", "hard", "sg"):
        radial_boundaries(key)
    neon()
    units_and_inputs()
    moving_box()
    water_cutoff()
    water_charge_neighbors()
    invalid_water_inputs()

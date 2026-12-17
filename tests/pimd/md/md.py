"""End-to-end MD checks with independent HDF5 decoding, including cross-layout replay."""

from copy import deepcopy
from itertools import combinations
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import h5py
import numpy as np


FRAME_FIELDS = ("position", "momentum", "gradient")


def run(case, directory, mode="no_para", ranks=1, error=None):
    data = deepcopy(case)
    if mode == "hybrid_para":
        data["parallel"] = {"ranks_per_trajectory": 2}
    path = directory.with_suffix(".json")
    path.write_text(json.dumps(data))
    command = [sys.argv[1]]
    if ranks > 1:
        split = sys.argv.index("--", 6)
        command = [*sys.argv[4:6], str(ranks), *sys.argv[6:split], *command, *sys.argv[split + 1:]]
    command.extend(["-p", str(path), "-d", str(directory), "-para_flag=" + mode, "-verbose"])
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=40)
    if error is not None:
        assert result.returncode > 0 and error.lower() in result.stdout.lower(), (command, error, result.stdout)
        assert "Classical MD completed" not in result.stdout
        return
    assert result.returncode == 0, (command, result.stdout)
    assert (directory / "input.json").read_bytes() == path.read_bytes()
    assert "Classical MD completed." in (directory / "psipimd.INFO").read_text()
    assert len(list(directory.glob("trajectory_*.h5"))) == data["control"]["ntraj"]


def verify(directory, ndof, index=0):
    with h5py.File(directory / f"trajectory_{index:06}.h5") as file:
        attrs = file.attrs
        assert attrs["trajectory_id"] == index and attrs["format_version"] == 3
        assert attrs["kind"] == "trajectory" and "positive gradient" in attrs["units"]
        assert attrs["physical_constants"] == "CODATA 2022"
        d = json.loads(attrs["definition"])
        assert "interval" not in d["thermostat"]
        np.testing.assert_allclose(d["solver"]["dt"], 0.1 / 0.024188843265864, rtol=1e-15)
        np.testing.assert_allclose(d["thermostat"]["temperature"], 300 / 315775.0248039871, rtol=1e-15)
        np.testing.assert_allclose(d["thermostat"]["gamma"], 0.01 * 0.024188843265864, rtol=1e-15)
        assert (attrs["valid_sample_count"], attrs["last_sample_step"]) == (7, 12)
        assert (attrs["valid_frame_count"], attrs["last_frame_step"]) == (4, 12)
        for name in file:
            field = file[name]
            assert field.dtype == ("uint64" if name.endswith("step") else "float64")
            assert np.isfinite(field[:]).all()
        for name in FRAME_FIELDS:
            assert file[name].shape == (4, ndof)
        for prefix, stride in (("sample_", 2), ("frame_", 4)):
            steps = np.arange(0, 13, stride)
            np.testing.assert_array_equal(file[prefix + "step"][:], steps)
            time = "time" if stride == 2 else "frame_time"
            np.testing.assert_array_equal(file[time][:], steps * d["solver"]["dt"])
        mass = np.array(d["system"]["physical_mass"])
        kinetic = (0.5 * file["momentum"][:] ** 2 / mass).sum(axis=1)
        np.testing.assert_allclose(file["kinetic_energy"][::2], kinetic, rtol=2e-15)
        np.testing.assert_array_equal(file["total_energy"][:], file["kinetic_energy"][:] + file["potential_energy"][:])
        with h5py.File(directory / f"checkpoint_{index:06}.h5") as saved:
            assert saved.attrs["step"] == 12 and saved.attrs["definition"] == attrs["definition"]
            assert saved["rng_state"].shape == (625,) and saved["rng_state"].dtype == "uint32"
            assert saved.attrs["format_version"] == 3
            assert saved.attrs["physical_constants"] == "CODATA 2022"
            for key in ("position", "momentum"):
                np.testing.assert_array_equal(saved[key][:], file[key][-1])
            assert set(saved) == {"position", "momentum", "rng_state"}


def compare(first, second):
    assert sorted(p.name for p in first.glob("*.h5")) == sorted(p.name for p in second.glob("*.h5"))
    for path in first.glob("*.h5"):
        with h5py.File(path) as a, h5py.File(second / path.name) as b:
            assert dict(a.attrs) == dict(b.attrs) and set(a) == set(b)
            for key in a:
                assert a[key].dtype == b[key].dtype and a[key].shape == b[key].shape
                assert a[key][:].tobytes() == b[key][:].tobytes(), (path, key)


def frame_selection(case, root):
    # Compare every subset against the same stochastic run with all fields enabled.
    trajectory = "trajectory_000000.h5"
    checkpoint = "checkpoint_000000.h5"
    full = root / "h2o"
    for size in range(len(FRAME_FIELDS) + 1):
        for fields in combinations(FRAME_FIELDS, size):
            data = deepcopy(case)
            data["output"]["frame_fields"] = list(reversed(fields))
            directory = root / ("_".join(fields) if fields else "energy_only")
            run(data, directory)
            with h5py.File(directory / trajectory) as file, h5py.File(full / trajectory) as ref:
                output = json.loads(file.attrs["definition"])["output"]
                assert output["frame_fields"] == list(fields)
                assert output["frame_interval"] == (4 if fields else 0)
                assert file.attrs["valid_frame_count"] == (4 if fields else 0)
                assert file.attrs["last_frame_step"] == (12 if fields else 0)
                expected = {"sample_step", "time", *case["estimators"]}
                if fields:
                    expected.update(("frame_step", "frame_time", *fields))
                assert set(file) == expected
                for key in expected:
                    np.testing.assert_array_equal(file[key][:], ref[key][:])
            with h5py.File(directory / checkpoint) as saved, h5py.File(full / checkpoint) as ref:
                for key in ref:
                    np.testing.assert_array_equal(saved[key][:], ref[key][:])

    # The legacy interval alone cannot opt into writing a trajectory.
    default = deepcopy(case)
    del default["output"]["frame_fields"]
    run(default, root / "interval_only")
    compare(root / "energy_only", root / "interval_only")
    del default["output"]
    run(default, root / "default")
    assert list((root / "default").glob("checkpoint_*.h5"))
    with h5py.File(root / "default" / trajectory) as file:
        assert set(file) == {"sample_step", "time", *case["estimators"]}


def isotope_cases(case, root):
    # Independent opendf d26e2b6e masses. Bare symbols use the non-averaged column.
    masses = {"H": 1.00782503207, "2H": 2.01410177812, "O": 15.99491461956, "16O": 15.99491461957,
              "18O": 17.99915961286, "13C": 13.00335483507}
    for name, species, tags in [
        ("d2o", "#h2o", ["2H", "16O", "2H"]), ("hdo", "#h2o", ["H", "O", "2H"]),
        ("heavy_o", "#h2o", ["H", "18O", "H"]), ("carbon", "#ch4", ["13C", "H", "H", "H", "H"]),
    ]:
        data = deepcopy(case)
        data["model"]["species"] = species
        data["system"]["isotopes"] = tags
        run(data, root / name)
        symbols = [tag.lstrip("0123456789") for tag in tags]
        values = [masses[tag] for tag in tags for _ in range(3)]
        with h5py.File(root / name / "trajectory_000000.h5") as f:
            system = json.loads(f.attrs["definition"])["system"]
            assert system["atom_types"] == symbols and "isotopes" not in system
            assert system["physical_mass"] == [m / 0.0005485799090441 for m in values]
        data["system"] = {"dimension": 3, "atom_types": symbols, "physical_mass": {"unit": "amu", "values": values}}
        run(data, root / (name + "_mass"))
        compare(root / name, root / (name + "_mass"))
    data = deepcopy(case)
    data["system"] = {"dimension": 3, "isotopes": ["2H", "16O", "2H"]}
    run(data, root / "explicit_d2o")
    compare(root / "d2o", root / "explicit_d2o")
    path = root / "water isotopes.txt"
    path.write_text("# Sites in H-O-H order\n\n2h\t16O # one more site\n  2H")
    for source, layout in (("reader", {"reader": "smallmol"}), ("explicit", {"dimension": 3})):
        data["system"] = dict(layout, isotope_file=str(path))
        run(data, root / (source + "_file"))
        compare(root / "d2o", root / (source + "_file"))
    data["system"] = {"reader": "smallmol", "isotopes": ["H", "O", "H"]}
    run(data, root / "default_water")
    compare(root / "h2o", root / "default_water")

    # Conflicts must fail before the reader attempts to open either path.
    missing = str(root / "missing.txt")
    for index, (system, reason) in enumerate([
        ({"reader": "smallmol", "isotope_file": missing}, "cannot open system.isotope_file"),
        ({"reader": "smallmol", "isotope_file": ""}, "nonempty string"),
        ({"reader": "smallmol", "isotope_file": 3}, "nonempty string"),
        ({"reader": "smallmol", "isotope_file": missing, "isotopes": ["H", "O", "H"]}, "exactly one"),
        ({"dimension": 3, "isotope_file": missing, "physical_mass": [1] * 9}, "exactly one"),
        ({"dimension": 2147483647, "isotope_file": str(path)}, "system.dimension"),
        ({"dimension": 3, "isotope_file": str(path), "atom_types": ["O", "H", "H"]}, "isotope_file[0]"),
    ]):
        data["system"] = system
        run(data, root / f"invalid_source_{index}", error=reason)
    data["system"] = {"reader": "smallmol", "isotope_file": str(path)}
    for index, (text, reason) in enumerate([
        ("# no atoms\n", "one label per atom"), ("H O", "one label per atom"),
        ("H O H H", "one label per atom"), ("H H O", "isotope_file[1]"),
        ("H O 4H", "unknown isotope"), ("H O 02H", "invalid isotope mass number"),
    ]):
        path.write_text(text)
        run(data, root / f"invalid_label_{index}", error=reason)


def cli(case, root):
    for name, size in (("h2o", 9), ("ch4", 15), ("nh3", 12), ("h2o2", 12), ("ch2o", 12), ("h5o2", 21)):
        case["model"]["species"] = "#" + name
        run(case, root / name)
        verify(root / name, size)
        defaults = {"H": 1.00782503207, "C": 12., "N": 14.00307400478, "O": 15.99491461956}
        with h5py.File(root / name / "trajectory_000000.h5") as file:
            system = json.loads(file.attrs["definition"])["system"]
            expected = [defaults[atom] / 0.0005485799090441 for atom in system["atom_types"] for _ in range(3)]
            assert system["physical_mass"] == expected
    case["model"]["species"] = "#h2o"
    obabo = deepcopy(case)
    obabo["solver"]["integrator"] = "OBABO"
    run(obabo, root / "obabo")
    verify(root / "obabo", 9)
    with h5py.File(root / "obabo/trajectory_000000.h5") as file:
        assert json.loads(file.attrs["definition"])["solver"]["integrator"] == "OBABO"
    del obabo["thermostat"]
    run(obabo, root / "obabo_without_bath", error="requires a Langevin thermostat")
    isotope_cases(case, root)
    frame_selection(case, root)
    coordinates = deepcopy(case)
    angstrom = [0.9572, 0, 0, 0, 0, 0, -0.239987, 0.927297, 0]
    coordinates["initialization"]["position"] = {"unit": "angstrom", "values": angstrom}
    run(coordinates, root / "angstrom")
    coordinates["initialization"]["position"] = [x / 0.529177210544 for x in angstrom]
    run(coordinates, root / "bohr")
    compare(root / "angstrom", root / "bohr")
    nve = deepcopy(case)
    del nve["thermostat"]
    nve["solver"]["integrator"] = "velocity_verlet"
    nve["initialization"]["momentum"] = "zero"
    del nve["output"]["frame_interval"]
    run(nve, root / "nve")
    with h5py.File(root / "nve/trajectory_000000.h5") as file:
        assert file["position"].shape == (7, 9) and not np.any(file["momentum"][0])
        explicit = deepcopy(nve)
        explicit["system"] = json.loads(file.attrs["definition"])["system"]
        explicit["initialization"] = {"position": file["position"][0].tolist(), "momentum": [0] * 9}
    run(explicit, root / "explicit")
    compare(root / "nve", root / "explicit")
    for i, (section, key, value, message) in enumerate([
        ("system", "isotopes", ["2H", "2H", "16O"], "isotopes[1]"),
        ("system", "isotopes", ["2H", "16O"], "isotopes"),
        ("system", "isotopes", ["4H", "O", "H"], "4H"),
        ("model", "species", "#none", "species"), ("solver", "method", "other", "solver.method"),
        ("solver", "action", "spring", "classical"), ("solver", "integrator", "velocity_verlet", "thermostat"),
        ("solver", "nbead", 2, "nbead"), ("thermostat", "gamma", "1 fs", "gamma"),
        ("thermostat", "interval", 1, "unsupported field"),
        ("output", "frame_interval", 3, "multiple"), ("initialization", "cell", [1] * 9, "cell"),
        ("output", "frame_interval", 0, "frame_interval"), ("control", "sample_interval", 0, "frame_interval"),
        ("output", "frame_fields", ["position", "position"], "frame_fields"),
        ("output", "frame_fields", ["force"], "frame_fields"),
        ("output", "frame_fields", "position", "frame_fields"), ("output", "frame_fields", [1], "frame_fields"),
        ("initialization", "position", [0] * 9, "coincident"),
    ]):
        bad = deepcopy(case)
        bad[section][key] = value
        directory = root / f"bad{i}"
        run(bad, directory, error=message)
        if section == "output":
            assert not list(directory.glob("*.h5"))
    for index, incomplete in enumerate(({"solver": {"method": "md"}}, {"model": case["model"]},
                                        {"solver": {"integrator": "BAOAB"}})):
        run(incomplete, root / f"missing{index}", error="ntraj")
    mismatched = restart_case(case, root / "ch2o/checkpoint_000000.h5")
    run(mismatched, root / "mismatched", error="shape")
    silent = deepcopy(case)
    silent["control"].update(initial_sample=False, sample_interval=0)
    silent["output"]["frame_fields"] = []
    del silent["estimators"]
    run(silent, root / "silent")
    with h5py.File(root / "silent/trajectory_000000.h5") as f:
        assert f.attrs["valid_frame_count"] == f.attrs["valid_sample_count"] == 0
        assert not set(f).intersection(FRAME_FIELDS)
    short = deepcopy(case)
    short["control"].update(initial_sample=False, nstep=2)
    run(short, root / "short")
    with h5py.File(root / "short/trajectory_000000.h5") as file:
        assert file["position"].shape == (0, 9)
    empty = restart_case(case, root / "short/trajectory_000000.h5")
    run(empty, root / "noframe", error="no valid frame")
    nve["initialization"]["momentum"] = "thermal"
    run(nve, root / "cold", error="temperature")
    nve["initialization"]["temperature"] = "300 K"
    run(nve, root / "hot")
    with h5py.File(root / "hot/trajectory_000000.h5") as a, h5py.File(root / "h2o/trajectory_000000.h5") as b:
        np.testing.assert_array_equal(a["momentum"][0], b["momentum"][0])


def restart_case(case, source, restore=False):
    new = deepcopy(case)
    del new["initialization"]
    new["restart"] = {"file": str(source), "restore_rng": restore}
    return new


def compare_endpoint(first, second):
    for path in first.glob("checkpoint_*.h5"):
        with h5py.File(path) as ref, h5py.File(second / path.name) as saved:
            for field in ("position", "momentum", "rng_state"):
                np.testing.assert_array_equal(ref[field][:], saved[field][:])


def obabo_restart(case, root):
    # The first segment must finish its second half bath before publishing step 5.
    full = deepcopy(case)
    full["solver"]["integrator"] = "OBABO"
    full["control"]["sample_interval"] = 1
    full["output"]["frame_interval"] = 1
    run(full, root / "obabo_full")
    first = deepcopy(full)
    first["control"]["nstep"] = 5
    run(first, root / "obabo_first")
    second = restart_case(full, root / "obabo_first/checkpoint_000000.h5", True)
    second["control"]["nstep"] = 7
    second["random"]["seed"] = 11
    run(second, root / "obabo_second")
    compare_endpoint(root / "obabo_full", root / "obabo_second")
    with h5py.File(root / "obabo_full/trajectory_000000.h5") as ref:
        for name, rows in (("first", slice(0, 6)), ("second", slice(5, 13))):
            with h5py.File(root / f"obabo_{name}/trajectory_000000.h5") as segment:
                for field in (*FRAME_FIELDS, "potential_energy", "kinetic_energy", "total_energy"):
                    np.testing.assert_array_equal(ref[field][rows], segment[field][:], err_msg=field)


def restart(case, root):
    obabo_restart(case, root)
    run(case, root / "full")
    part = deepcopy(case)
    part["control"]["nstep"] = 5
    run(part, root / "part")
    checkpoint = root / "part/checkpoint_000000.h5"
    trajectory = root / "part/trajectory_000000.h5"
    original = checkpoint.read_bytes()
    standalone = root / "independent.h5"
    standalone.write_bytes(original)
    new = restart_case(case, standalone, True)
    new["control"].update(nstep=7, sample_interval=1)
    new["random"]["seed"] = 11
    run(new, root / "joined")
    compare_endpoint(root / "full", root / "joined")
    with h5py.File(root / "joined/trajectory_000000.h5") as segment, h5py.File(checkpoint) as saved:
        assert saved.attrs["step"] == 5
        np.testing.assert_array_equal(segment["sample_step"][:], np.arange(8))
        for field in ("position", "momentum"):
            np.testing.assert_array_equal(segment[field][0], saved[field][:])
        assert json.loads(segment.attrs["definition"])["random"] == {"restore_rng": True}
    assert standalone.read_bytes() == original

    # Earlier v3 files carry atomic coordinates and momenta without the provenance attribute.
    with h5py.File(standalone, "r+") as legacy:
        del legacy.attrs["physical_constants"]
    run(new, root / "untagged")
    compare_endpoint(root / "full", root / "untagged")

    # A trajectory supplies its last valid frame (step 4), not the final checkpoint (step 5).
    frame = restart_case(case, trajectory)
    run(frame, root / "from_frame")
    with h5py.File(trajectory) as source, h5py.File(root / "from_frame/trajectory_000000.h5") as saved:
        for field in ("position", "momentum"):
            np.testing.assert_array_equal(saved[field][0], source[field][-1])
    run(restart_case(case, trajectory, True), root / "no_rng", error="restore_rng")
    earlier = root / "earlier.h5"
    earlier.write_bytes(trajectory.read_bytes())
    with h5py.File(earlier, "r+") as f:
        f.attrs.modify("valid_frame_count", 1)
        del f.attrs["definition"]
        del f["frame_time"]
    run(restart_case(case, earlier), root / "earlier")
    with h5py.File(trajectory) as src, h5py.File(root / "earlier/trajectory_000000.h5") as dst:
        for field in ("position", "momentum"):
            np.testing.assert_array_equal(dst[field][0], src[field][0])
    for field, message in (("valid_frame_count", "frame"), ("momentum", "momentum")):
        damaged = root / f"{field}.h5"
        damaged.write_bytes(trajectory.read_bytes())
        with h5py.File(damaged, "r+") as f:
            if field == "valid_frame_count":
                f.attrs.modify(field, len(f["position"]) + 1)
            else:
                del f[field]
        run(restart_case(case, damaged), root / field, error=message)
    # With no step-zero sample, the sample at step 6 still points to the frame at step 4.
    periodic = deepcopy(case)
    periodic["control"].update(nstep=6, initial_sample=False)
    run(periodic, root / "periodic")
    path = root / "periodic/trajectory_000000.h5"
    run(restart_case(case, path), root / "periodic_import")
    with h5py.File(path) as src, h5py.File(root / "periodic_import/trajectory_000000.h5") as dst:
        assert src["frame_step"][-1] == 4 and src["sample_step"][-1] == 6
        np.testing.assert_array_equal(dst["position"][0], src["position"][-1])

    frame["restart"]["momentum"] = False
    run(frame, root / "obsolete_momentum", error="restart.momentum")
    del frame["restart"]["momentum"]
    frame["initialization"] = {"momentum": [0.25] * 9}
    run(frame, root / "explicit_p", error="either restart or initialization")

    changed = restart_case(case, checkpoint)
    isotopes = root / "restart-masses.txt"
    isotopes.write_text("2H 16O 2H\n")
    changed["system"]["isotope_file"] = str(isotopes)
    changed["solver"].update(integrator="velocity_verlet", dt="0.05 fs")
    del changed["thermostat"]
    del changed["random"]
    run(changed, root / "new_mass")
    with h5py.File(checkpoint) as saved, h5py.File(root / "new_mass/trajectory_000000.h5") as result:
        np.testing.assert_array_equal(result["momentum"][0], saved["momentum"][:])
        d = json.loads(result.attrs["definition"])
        expected = np.repeat([2.01410177812, 15.99491461957, 2.01410177812], 3) / 0.0005485799090441
        np.testing.assert_array_equal(d["system"]["physical_mass"], expected)
        assert str(d["random"]["seed"]) in (root / "new_mass/psipimd.INFO").read_text()
        kinetic = (0.5 * saved["momentum"][:] ** 2 / d["system"]["physical_mass"]).sum()
        np.testing.assert_allclose(result["kinetic_energy"][0], kinetic, rtol=2e-15)
    assert checkpoint.read_bytes() == original
    bad = deepcopy(new)
    bad["restart"]["mode"] = "resume"
    run(bad, root / "obsolete", error="restart.mode")

    # Only the new segment's schedule controls the run.
    with h5py.File(standalone, "r+") as f:
        f.attrs.modify("step", 99)
        f.attrs.modify("trajectory_id", 1)
        del f.attrs["definition"]
    run(new, root / "different_source_step")
    compare_endpoint(root / "joined", root / "different_source_step")

    for key, message in [("format_version", "unsupported"), ("units", "units"),
                         ("position", "nonfinite"), ("momentum", "momentum"), ("rng_state", "cursor"),
                         ("shape", "shape")]:
        standalone.write_bytes(original)
        with h5py.File(standalone, "r+") as f:
            if key == "shape":
                del f["position"]
                f.create_dataset("position", (1,), dtype="float64")
            elif key == "momentum":
                del f[key]
                f.create_dataset(key, (9,), dtype="float32")
            elif key == "position":
                f[key][0] = np.inf
            elif key == "rng_state":
                f[key][-1] = 999
            else:
                f.attrs.modify(key, {"units": "unknown", "format_version": 2}[key])
        run(new, root / f"bad_{key}", error=message)
    standalone.write_bytes(original)
    with h5py.File(standalone, "r+") as f:
        del f["rng_state"]
    run(new, root / "missing_rng", error="rng_state")
    new["restart"]["restore_rng"] = False
    run(new, root / "fresh_rng")
    with h5py.File(standalone) as saved:
        direct = deepcopy(new)
        del direct["restart"]
        direct["initialization"] = {key: saved[key][:].tolist() for key in ("position", "momentum")}
    run(direct, root / "direct")
    compare(root / "fresh_rng", root / "direct")


def compare_layouts(case, root):
    run(case, root / "serial")
    for mode, ranks in (("traj_para", 4), ("calc_para", 3), ("hybrid_para", 4)):
        run(case, root / mode, mode, ranks)
        compare(root / "serial", root / mode)
    part = deepcopy(case)
    part["control"]["nstep"] = 5
    part["output"]["frame_fields"] = []
    run(part, root / "part", "traj_para", 4)
    new = restart_case(case, root / "part", True)
    new["control"]["nstep"] = 7
    run(new, root / "joined", "hybrid_para", 4)
    compare_endpoint(root / "serial", root / "joined")
    return new


def mpi(case, root):
    case["control"]["ntraj"] = 5
    obabo = deepcopy(case)
    obabo["solver"]["integrator"] = "OBABO"
    (root / "obabo").mkdir()
    compare_layouts(obabo, root / "obabo")
    new = compare_layouts(case, root)
    with h5py.File(root / "part/checkpoint_000001.h5", "r+") as f:
        f["momentum"][0] = np.nan
    run(new, root / "fail", "hybrid_para", 4, error="trajectory 1")
    assert not (root / "fail/trajectory_000002.h5").exists()
    del case["random"]
    run(case, root / "automatic", "traj_para", 4)
    with h5py.File(root / "automatic/checkpoint_000000.h5") as f:
        case["random"] = {"seed": json.loads(f.attrs["definition"])["random"]["seed"]}
    run(case, root / "replay")
    compare(root / "automatic", root / "replay")


if __name__ == "__main__":
    config = json.loads(Path(sys.argv[2]).read_text())
    config["control"].update(ntraj=1, nstep=12, check_interval=3, sample_interval=2)
    config["output"].update(frame_interval=4, checkpoint_interval=6)
    with tempfile.TemporaryDirectory() as temp:
        {"cli": cli, "restart": restart, "mpi": mpi}[sys.argv[3]](config, Path(temp))

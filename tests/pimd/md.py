"""End-to-end MD checks with independent HDF5 decoding, including cross-layout replay."""

from copy import deepcopy
from itertools import combinations
import json
from pathlib import Path
import shutil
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
        assert attrs["trajectory_id"] == index and attrs["format_version"] == 2
        assert attrs["kind"] == "trajectory" and "positive gradient" in attrs["units"]
        d = json.loads(attrs["definition"])
        assert d["solver"]["dt"] == 4.134137333518211
        assert d["thermostat"]["temperature"] == 300 / 315775.01172361453
        np.testing.assert_allclose(d["thermostat"]["gamma"], 0.01 / 41.34137333518211, rtol=1e-15)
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
            assert saved.attrs["next_step"] == 13 and saved.attrs["definition"] == attrs["definition"]
            assert saved["rng_state"].shape == (625,) and saved["rng_state"].dtype == "uint32"
            assert saved.attrs["format_version"] == 2
            for key in FRAME_FIELDS:
                np.testing.assert_array_equal(saved[key][:], file[key][-1])
            assert saved["potential_energy"][0] == file["potential_energy"][-1]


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
                for key in set(ref) - {"last_frame"}:
                    np.testing.assert_array_equal(saved[key][:], ref[key][:])
                assert ("last_frame" in saved) == bool(fields)
                if fields:
                    np.testing.assert_array_equal(saved["last_frame"][:], [ref[key][:] for key in fields])

    # The legacy interval alone cannot opt into writing a trajectory.
    default = deepcopy(case)
    del default["output"]["frame_fields"]
    run(default, root / "interval_only")
    compare(root / "energy_only", root / "interval_only")
    del default["output"]
    run(default, root / "default")
    assert not list((root / "default").glob("checkpoint_*.h5"))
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
            assert system["physical_mass"] == [m / 0.00054857996886022891 for m in values]
        data["system"] = {"dimension": 3, "atom_types": symbols, "physical_mass": {"unit": "amu", "values": values}}
        run(data, root / (name + "_mass"))
        compare(root / name, root / (name + "_mass"))
    data = deepcopy(case)
    data["system"] = {"dimension": 3, "isotopes": ["2H", "16O", "2H"]}
    run(data, root / "explicit_d2o")
    compare(root / "d2o", root / "explicit_d2o")
    data["system"] = {"reader": "smallmol", "isotopes": ["H", "O", "H"]}
    run(data, root / "default_water")
    compare(root / "h2o", root / "default_water")


def cli(case, root):
    for name, size in (("h2o", 9), ("ch4", 15), ("nh3", 12), ("h2o2", 12), ("ch2o", 12), ("h5o2", 21)):
        case["model"]["species"] = "#" + name
        run(case, root / name)
        verify(root / name, size)
        defaults = {"H": 1.00782503207, "C": 12., "N": 14.00307400478, "O": 15.99491461956}
        with h5py.File(root / name / "trajectory_000000.h5") as file:
            system = json.loads(file.attrs["definition"])["system"]
            expected = [defaults[atom] / 0.00054857996886022891 for atom in system["atom_types"] for _ in range(3)]
            assert system["physical_mass"] == expected
    case["model"]["species"] = "#h2o"
    isotope_cases(case, root)
    frame_selection(case, root)
    coordinates = deepcopy(case)
    angstrom = [0.9572, 0, 0, 0, 0, 0, -0.239987, 0.927297, 0]
    coordinates["initialization"]["position"] = {"unit": "angstrom", "values": angstrom}
    run(coordinates, root / "angstrom")
    coordinates["initialization"]["position"] = [x / 0.52917721042605914 for x in angstrom]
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
    mismatched = resume_case(case, root / "ch2o/checkpoint_000000.h5")
    mismatched["restart"]["mode"] = "import"
    mismatched["model"]["species"] = "#nh3"
    mismatched["system"] = {"dimension": 3, "physical_mass": [1800] * 12}
    run(mismatched, root / "mismatched", error="incompatible MD import")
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
    empty = resume_case(case, root / "short/trajectory_000000.h5")
    empty["restart"]["mode"] = "import"
    run(empty, root / "noframe", error="no valid frame")
    nve["initialization"]["momentum"] = "thermal"
    run(nve, root / "cold", error="temperature")
    nve["initialization"]["temperature"] = "300 K"
    run(nve, root / "hot")
    with h5py.File(root / "hot/trajectory_000000.h5") as a, h5py.File(root / "h2o/trajectory_000000.h5") as b:
        np.testing.assert_array_equal(a["momentum"][0], b["momentum"][0])


def resume_case(case, source):
    new = deepcopy(case)
    del new["initialization"]
    new["restart"] = {"mode": "resume", "file": str(source)}
    return new


def selected_restart(case, root):
    # The checkpoint at step 5 lies between samples and precedes the last saved frame.
    for index, fields in enumerate(([], ["position"], ["momentum", "gradient"])):
        data = deepcopy(case)
        data["output"]["frame_fields"] = fields
        full = root / f"full{index}"
        run(data, full)
        part = deepcopy(data)
        part["control"]["nstep"] = 8
        part["output"]["checkpoint_interval"] = 5
        part["output"]["frame_fields"].reverse()
        source = root / f"part{index}"
        run(part, source)
        resumed = root / f"resumed{index}"
        run(resume_case(data, source), resumed)
        compare(full, resumed)

        imported = resume_case(case, source / "trajectory_000000.h5")
        imported["restart"]["mode"] = "import"
        if fields == ["position"]:
            run(imported, root / "from_position")
            with h5py.File(source / "trajectory_000000.h5") as history, \
                    h5py.File(root / "from_position/trajectory_000000.h5") as result:
                np.testing.assert_array_equal(result["position"][0], history["position"][-1])
                assert not np.any(result["momentum"][0])
            imported["restart"]["momentum"] = True
            run(imported, root / "no_momentum", error="momentum")
        elif fields:
            run(imported, root / "no_position", error="position")
        else:
            # The full dynamical state remains importable when frames are disabled.
            imported["restart"].update(file=str(source / "checkpoint_000000.h5"), momentum=True)
            run(imported, root / "from_state")
            with h5py.File(source / "checkpoint_000000.h5") as saved, \
                    h5py.File(root / "from_state/trajectory_000000.h5") as result:
                for key in FRAME_FIELDS:
                    np.testing.assert_array_equal(result[key][0], saved[key][:])


def restart(case, root):
    selected_restart(case, root)
    run(case, root / "full")
    part = deepcopy(case)
    part["control"]["nstep"] = 8
    part["output"]["checkpoint_interval"] = 5
    source = root / "part"
    run(part, source)
    checkpoint = source / "checkpoint_000000.h5"
    history = source / "trajectory_000000.h5"
    before = (checkpoint.read_bytes(), history.read_bytes())
    new = resume_case(case, checkpoint)
    run(new, root / "resumed")
    compare(root / "full", root / "resumed")
    equivalent = deepcopy(new)
    equivalent["solver"]["dt"] = "0.0001 ps"
    equivalent["thermostat"]["gamma"] = "10 ps^-1"
    equivalent["system"]["isotopes"] = ["H", "O", "H"]
    run(equivalent, root / "unit_resume")
    compare(root / "full", root / "unit_resume")
    changed = deepcopy(new)
    changed["system"]["isotopes"] = ["2H", "O", "2H"]
    run(changed, root / "different_isotopes", error="incompatible")
    changed["restart"].update(mode="import", momentum=True)
    run(changed, root / "new_isotopes")
    with h5py.File(checkpoint) as saved, h5py.File(root / "new_isotopes/trajectory_000000.h5") as result:
        np.testing.assert_array_equal(result["momentum"][0], saved["momentum"][:])
        mass = np.repeat([2.01410177812, 15.99491461956, 2.01410177812], 3) / 0.00054857996886022891
        kinetic = (0.5 * saved["momentum"][:] ** 2 / mass).sum()
        np.testing.assert_allclose(result["kinetic_energy"][0], kinetic, rtol=2e-15)
    assert before == (checkpoint.read_bytes(), history.read_bytes())
    legacy = root / "legacy"
    shutil.copytree(source, legacy)
    for path in (checkpoint, history):
        with h5py.File(legacy / path.name, "r+") as file:
            file.attrs.modify("format_version", 1)
        imported = resume_case(case, legacy / path.name)
        imported["restart"]["mode"] = "import"
        run(imported, root / f"legacy_import_{path.stem}", error="unsupported")
    run(resume_case(case, legacy), root / "legacy_resume", error="unsupported")
    with h5py.File(checkpoint) as saved, h5py.File(history) as frames:
        for i, (file, take_p, momentum) in enumerate(((checkpoint, True, None), (history, False, "thermal"),
                                                     (history, True, None), (checkpoint, False, [0.25] * 9))):
            imported = deepcopy(new)
            imported["restart"] = {"mode": "import", "file": str(file), "momentum": take_p}
            imported["random"]["seed"] = 42
            if not take_p:
                imported["initialization"] = {"momentum": momentum}
            run(imported, root / f"import{i}")
            with h5py.File(root / f"import{i}/trajectory_000000.h5") as f:
                assert f["frame_step"][0] == 0
                src, row = (saved, slice(None)) if file == checkpoint else (frames, -1)
                np.testing.assert_array_equal(f["position"][0], src["position"][row])
                if take_p:
                    np.testing.assert_array_equal(f["momentum"][0], src["momentum"][row])
                elif isinstance(momentum, list):
                    np.testing.assert_array_equal(f["momentum"][0], momentum)
                else:
                    assert np.any(f["momentum"][0]) and not np.array_equal(f["momentum"][0], frames["momentum"][-1])
    for i, (section, key, value) in enumerate([
        ("random", "seed", 1), ("solver", "dt", 1.0), ("thermostat", "temperature", "299 K"),
        ("thermostat", "gamma", 0.1), ("control", "sample_interval", 1), ("control", "initial_sample", False),
        ("output", "frame_interval", 6), ("output", "frame_fields", ["gradient"]),
    ]):
        bad = deepcopy(new)
        bad[section][key] = value
        run(bad, root / f"incompatible{i}", error="incompatible")
    changed_mass = deepcopy(new)
    with h5py.File(history) as f:
        changed_mass["system"] = json.loads(f.attrs["definition"])["system"]
    changed_mass["system"]["physical_mass"][0] += 1
    run(changed_mass, root / "mass", error="incompatible")
    other = deepcopy(part)
    other["initialization"]["momentum"] = "zero"
    run(other, root / "unrelated")
    shutil.copyfile(checkpoint, root / "unrelated" / checkpoint.name)
    run(resume_case(case, root / "unrelated"), root / "wronghistory", error="history boundary")
    for i, key in enumerate(("valid_sample_count", "last_frame_step")):
        target = root / f"damaged{i}"
        shutil.copytree(source, target)
        with h5py.File(target / history.name, "r+") as f:
            f.attrs.modify(key, 999)
        run(resume_case(case, target), root / f"progress{i}", error="output")
    target = root / "overlap"
    shutil.copytree(root / "full", target)
    with h5py.File(target / checkpoint.name, "r+") as f:
        f["position"][0] += 0.01
    run(resume_case(case, target), root / "wrongframe", error="disagrees with frame")
    with h5py.File(target / history.name, "r+") as f:
        del f["momentum"]
    selected = resume_case(case, target / history.name)
    selected["restart"].update(mode="import", momentum=True)
    run(selected, root / "missingmomentum", error="momentum")
    selected["restart"]["momentum"] = False
    run(selected, root / "positiononly")
    for i, (path, key, value, message) in enumerate([
        (history, "sample_step", 3, "step or time"), (history, "frame_time", 1, "step or time"),
        (history, "gradient", np.nan, "nonfinite"), (checkpoint, "position", np.inf, "nonfinite"),
        (checkpoint, "rng_state", 999, "cursor"), (checkpoint, "momentum", None, "momentum"),
        (history, "position", None, "position"),
    ]):
        shutil.copytree(source, root / f"corrupt{i}")
        with h5py.File(root / f"corrupt{i}" / path.name, "r+") as f:
            if value is None:
                shape = f[key].shape
                del f[key]
                f.create_dataset(key, shape if i == 5 else (1,), dtype="float32" if i == 5 else "float64")
            else:
                f[key][-1 if key == "rng_state" else 0] = value
        run(resume_case(case, root / f"corrupt{i}"), root / f"reject{i}", error=message)


def mpi(case, root):
    case["control"]["ntraj"] = 5
    run(case, root / "serial")
    for mode, ranks in (("traj_para", 4), ("calc_para", 3), ("hybrid_para", 4)):
        run(case, root / mode, mode, ranks)
        compare(root / "serial", root / mode)
    part = deepcopy(case)
    part["control"]["nstep"] = 5
    part["output"]["checkpoint_interval"] = 5
    run(part, root / "part", "traj_para", 4)
    resume = resume_case(case, root / "part")
    run(resume, root / "joined", "hybrid_para", 4)
    compare(root / "serial", root / "joined")
    with h5py.File(root / "part/checkpoint_000001.h5", "r+") as f:
        f.attrs.modify("trajectory_id", 0)
    run(resume, root / "fail", "hybrid_para", 4, error="trajectory 1")
    assert not (root / "fail/trajectory_000002.h5").exists()
    for index, fields in enumerate(([], ["gradient"])):
        case["output"]["frame_fields"] = fields
        baseline = root / f"baseline{index}"
        run(case, baseline)
        part["output"]["frame_fields"] = fields
        source = root / f"source{index}"
        run(part, source, "calc_para", 3)
        destination = root / f"destination{index}"
        run(resume_case(case, source), destination, "traj_para", 4)
        compare(baseline, destination)


if __name__ == "__main__":
    config = json.loads(Path(sys.argv[2]).read_text())
    config["control"].update(ntraj=1, nstep=12, check_interval=3, sample_interval=2)
    config["output"].update(frame_interval=4, checkpoint_interval=6)
    with tempfile.TemporaryDirectory() as temp:
        {"cli": cli, "restart": restart, "mpi": mpi}[sys.argv[3]](config, Path(temp))

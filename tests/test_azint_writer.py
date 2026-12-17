"Test the real NXWriter with simulated azint results."

from contextlib import closing
from types import SimpleNamespace

import h5py
import numpy as np
import pytest

import azint_writer


NR = 100
NA = 36
WAVELENGTH = 3.54249e-11  # metres

INSTRUMENT_FIELDS = (
    "name",
    "monochromator/energy",
    "monochromator/wavelength",
    "source/name",
    "source/probe",
    "source/type",
)

SCALAR_FIELDS = (
    "definition",
    "monitor_applied",
    "normalization_applied",
    "polarization_applied",
    "solid_angle_applied",
    "reduction/date",
    "reduction/note",
    "reduction/program",
    "reduction/reference",
    "reduction/version",
    "reduction/input/azimuth_bins",
    "reduction/input/error_model",
    "reduction/input/mask",
    "reduction/input/n_splitting",
    "reduction/input/polarization_factor",
    "reduction/input/poni",
    "reduction/input/radial_bins",
    "reduction/input/solid_angle",
    "reduction/input/unit",
    "reduction/input/wavelength",
)


@pytest.fixture
def ai():
    """Only the integration metadata and normalization arrays used by NXWriter."""
    norm_2d = np.arange(1, NA * NR + 1, dtype=np.float32).reshape(NA, NR)
    return SimpleNamespace(
        poni={"wavelength": WAVELENGTH},
        radial_bins=NR,
        azimuth_bins=NA,
        radial_axis=np.arange(NR, dtype=float) + 0.5,
        azimuth_axis=(np.arange(NA, dtype=float) + 0.5) * (360 / NA),
        n_splitting=2,
        error_model="poisson",
        solid_angle=True,
        polarization_factor=0.965,
        normalized=True,
        unit="2th",
        mask=None,
        mask_path=None,
        norm_1d=norm_2d.sum(axis=0),
        norm_2d=norm_2d,
    )


def make_frame(index=0):
    """Return (I, errors_1d, cake, errors_2d) with distinct values per frame."""
    cake = np.arange(1, NA * NR + 1, dtype=np.float32).reshape(NA, NR)
    cake += index * NA * NR
    intensity = cake.mean(axis=0)
    return intensity, np.sqrt(intensity), cake, np.sqrt(cake)


def make_writer(path, ai, *, write_1d=True, write_2d=True):
    return azint_writer.NXWriter(
        ai=ai,
        output_file=str(path),
        write_1d=write_1d,
        write_2d=write_2d,
        instrument_name="DanMAX",
        source_name="MAX IV",
        source_type="Synchrotron X-ray Source",
        source_probe="x-ray",
    )


def expected_shapes(roots, frame_count):
    """Build the required absolute paths for normalized data with errors."""
    expected = {f"/entry/instrument/{name}": () for name in INSTRUMENT_FIELDS}
    for mode, root in roots.items():
        for field in SCALAR_FIELDS:
            expected[f"{root}/{field}"] = ()

        data = f"{root}/data"
        bins = (NR,)
        if mode == "azint2d":
            bins = (NA, NR)
            expected[f"{data}/azimuthal_axis"] = (NA,)
            expected[f"{data}/azimuthal_axis_edges"] = (NA + 1,)

        expected[f"{data}/I"] = (frame_count, *bins)
        expected[f"{data}/I_errors"] = (frame_count, *bins)
        expected[f"{data}/norm"] = bins
        expected[f"{data}/radial_axis"] = (NR,)
        expected[f"{data}/radial_axis_edges"] = (NR + 1,)
    return expected


def check_layout(output, expected):
    """Report all missing paths, wrong object types and wrong shapes together."""
    problems = []
    for path, shape in expected.items():
        # Direct lookup checks both PONI paths even when they share an object.
        item = output.get(path)
        if item is None:
            problems.append(f"Missing dataset or broken link: {path}")
        elif not isinstance(item, h5py.Dataset):
            problems.append(f"{path}: expected Dataset, found {type(item).__name__}")
        elif item.shape != shape:
            problems.append(f"{path}: expected shape {shape}, found {item.shape}")
    if problems:
        details = "\n".join(f"  - {problem}" for problem in problems)
        pytest.fail(f"ALARM: {output.filename} failed validation\n{details}")


@pytest.mark.parametrize(
    "write_1d, write_2d, roots",
    [
        pytest.param(
            True, True,
            {"azint1d": "/entry/azint1d", "azint2d": "/entry/azint2d"},
            id="combined",
        ),
        pytest.param(True, False, {"azint1d": "/entry"}, id="1d-only"),
        pytest.param(False, True, {"azint2d": "/entry"}, id="2d-only"),
    ],
)
@pytest.mark.parametrize("frame_count", [1, 101], ids=["one-frame", "past-100"])
def test_nxwriter(tmp_path, ai, write_1d, write_2d, roots, frame_count):
    """Check all three layouts, including growth beyond the first 100 slots."""
    path = tmp_path / "output.h5"
    writer = make_writer(path, ai, write_1d=write_1d, write_2d=write_2d)
    # closing() calls writer.close() even if a write fails.
    with closing(writer):
        for index in range(frame_count):
            writer.add_data(make_frame(index))

    assert path.is_file(), f"ALARM: {path} was not created"
    with h5py.File(path, "r") as output:
        check_layout(output, expected_shapes(roots, frame_count))
        instrument = output["/entry/instrument"]
        assert instrument["name"].asstr()[()] == "DanMAX"
        assert instrument["source/name"].asstr()[()] == "MAX IV"
        assert instrument["monochromator/wavelength"][()] == pytest.approx(
            WAVELENGTH * 1e10
        )

        # Rebuild expected values independently of the arrays passed to add_data().
        frames = [make_frame(index) for index in range(frame_count)]
        for mode, root in roots.items():
            entry = output[root]
            assert entry["definition"].asstr()[()] == f"NX{mode}"
            assert entry["normalization_applied"][()]
            assert not entry["monitor_applied"][()]
            inputs = entry["reduction/input"]
            assert inputs["poni"].asstr()[()] == f"wavelength: {WAVELENGTH}"
            assert inputs["radial_bins"][()] == NR
            assert inputs["azimuth_bins"][()] == NA
            assert inputs["unit"].asstr()[()] == ai.unit
            assert inputs["error_model"].asstr()[()] == ai.error_model

            data = entry["data"]
            np.testing.assert_array_equal(data["radial_axis"][()], ai.radial_axis)
            np.testing.assert_allclose(data["radial_axis_edges"][()], np.arange(NR + 1))
            if mode == "azint2d":
                offset, norm = 2, ai.norm_2d
                np.testing.assert_array_equal(data["azimuthal_axis"][()], ai.azimuth_axis)
                np.testing.assert_allclose(
                    data["azimuthal_axis_edges"][()], np.linspace(0, 360, NA + 1)
                )
            else:
                offset, norm = 0, ai.norm_1d

            np.testing.assert_array_equal(data["norm"][()], norm)
            for name, position in (("I", offset), ("I_errors", offset + 1)):
                expected = np.stack([frame[position] for frame in frames])
                np.testing.assert_array_equal(
                    data[name][()], expected, err_msg=f"{root}/data/{name}"
                )


def test_1d_without_azimuth_errors_or_normalization(tmp_path, ai):
    ai.azimuth_bins = None
    ai.azimuth_axis = None
    ai.error_model = None
    ai.normalized = False
    ai.norm_1d = ai.norm_2d = None
    path = tmp_path / "raw_1d.h5"
    intensity = make_frame()[0]
    with closing(make_writer(path, ai, write_2d=False)) as writer:
        writer.add_data((intensity, None, None, None))

    with h5py.File(path, "r") as output:
        data = output["/entry/data"]
        np.testing.assert_array_equal(data["I"][()], intensity[None, :])
        assert "I_errors" not in data
        assert "norm" not in data
        assert "azimuthal_axis" not in data
        assert not output["/entry/normalization_applied"][()]


def test_rejects_disabled_outputs(tmp_path, ai):
    with pytest.raises(ValueError):
        make_writer(tmp_path / "invalid.h5", ai, write_1d=False, write_2d=False)


def test_rejects_2d_without_azimuth_axis(tmp_path, ai):
    ai.azimuth_axis = None
    ai.azimuth_bins = None
    with pytest.raises(ValueError):
        make_writer(tmp_path / "invalid.h5", ai, write_2d=True)


def test_rejected_frame_does_not_consume_a_slot(tmp_path, ai):
    path = tmp_path / "retry.h5"
    intensity, errors, cake, cake_errors = make_frame()
    valid = make_frame(1)
    with closing(make_writer(path, ai)) as writer:
        with pytest.raises(ValueError, match="azint2d/data/I"):
            writer.add_data((intensity, errors, cake[:-1], cake_errors))
        writer.add_data(valid)

    with h5py.File(path, "r") as output:
        np.testing.assert_array_equal(output["/entry/azint1d/data/I"][()], valid[0][None, :])
        np.testing.assert_array_equal(output["/entry/azint2d/data/I"][()], valid[2][None, :])


def test_close_twice_and_reject_further_writes(tmp_path, ai):
    writer = make_writer(tmp_path / "closed.h5", ai)
    with closing(writer):
        writer.add_data(make_frame())
    writer.close()
    with pytest.raises(RuntimeError, match="closed"):
        writer.add_data(make_frame(1))

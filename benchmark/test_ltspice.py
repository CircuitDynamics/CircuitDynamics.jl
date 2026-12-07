import unittest
import csv
import contextlib
import io
import json
import math
import subprocess
import sys
import tomllib
import xml.etree.ElementTree as ET
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from ltspice import (
    DEFAULT_EXECUTABLE,
    Job,
    circuit_netlist,
    line_netlist,
    number,
    parse_log,
    regenerate_report,
    resample,
    run_job,
    write_report as legacy_write_report,
)

RESULTS = Path(__file__).resolve().parent / "results"
sys.path.insert(0, str(Path(__file__).resolve().parent / "ltspice"))
import compare
from compare_support import (
    InvalidOutput, UnsupportedCase, Waveform, error_metrics, matched_candidate,
    physical_netlist, read_waveform, request_text, safe_name, write_batch_request, write_request,
)
from ltspice_plots import matched_waveforms, report_plots


def fixture(name="native_rc"):
    return {
        "name": name,
        "parameters": {
            "bias": 0.1, "amplitude": 0.2, "f0": 1000.0, "resistance": 100.0,
            "inductance": 0.0, "capacitance": 1e-6, "conductance": 0.0,
            "cubic": 2e-5, "saturation_current": 1e-6, "thermal_voltage": 0.1,
            "transit_time": 1e-4, "maxstep": 1 / 256000, "rtol": 1e-9, "atol": 1e-11,
        },
        "frequency_hz": np.geomspace(100, 10000, 81).tolist(),
        "output_time_s": np.linspace(0, 0.006, 385).tolist(),
    }


class LTspiceTests(unittest.TestCase):
    def test_initial_conditions_only_in_transient(self):
        case = fixture("native_rlc")
        case["parameters"]["inductance"] = 1e-3
        for analysis in ("dc", "ac"):
            text = circuit_netlist(case, analysis)
            self.assertNotIn("IC=", text)
            self.assertIn("Rser=0", text)
        transient = circuit_netlist(case, "td")
        self.assertEqual(transient.count("IC=0"), 2)
        self.assertIn(" UIC\n", transient)
        self.assertIn("1000 0 0 90)", transient)

    def test_charge_laws_and_leakage(self):
        capacitor = circuit_netlist(fixture("nonlinear_capacitor"), "td")
        self.assertIn("Q=(", capacitor)
        self.assertIn("*x**3/3", capacitor)
        diode = circuit_netlist(fixture("diode_diffusion"), "ac")
        self.assertIn("Bdiode a 0 I=(", diode)
        self.assertIn("exp(V(a)/", diode)
        self.assertIn("exp(x/", diode)
        case = fixture("lossy_capacitor")
        case["parameters"]["conductance"] = 0.002
        self.assertIn("Rleak a 0 500", circuit_netlist(case, "td"))

    def test_log_encodings_quantization_and_failures(self):
        text = "Total elapsed time: 0.000 seconds.\nmethod = modified trap\naccept = 123\n"
        for encoding in ("utf-8", "utf-16", "utf-16-le"):
            metrics = parse_log(text.encode(encoding))
            self.assertEqual(metrics["simulator_seconds"], 0)
            self.assertEqual(metrics["counters"]["accept"], 123)
            self.assertEqual(metrics["integration_method"], "modified trap")
        for text in ("Fatal Error: invalid netlist", "timestep too small", "no timing marker"):
            with self.assertRaises(RuntimeError):
                parse_log(text.encode())

    def test_interpolation_does_not_extrapolate(self):
        axis, voltage = np.array([0.0, 0.5, 1.0]), np.array([[0.0, 1.0, 2.0]])
        np.testing.assert_allclose(resample(axis, voltage, np.array([0.25, 0.75])), [[0.5, 1.5]])
        with self.assertRaises(RuntimeError):
            resample(axis, voltage, np.array([-0.1, 0.5]))
        with self.assertRaises(RuntimeError):
            resample(axis, voltage, np.array([0.0, 1.1]))

    def test_line_keeps_physical_ladder(self):
        base = "Vdrive source 0 DC 0 AC 1\nL1 n0 n1 2.5e-7\nC0 n0 0 5e-11\n.end\n"
        line = {"pulse_delay": 2e-9, "pulse_width": 8e-9, "pulse_amplitude": 1.0,
            "stop": 70e-9, "maxstep": 2**-36, "probes": ["n0", "n1"]}
        for profile in ("benchmark", "strict"):
            text = line_netlist(base, line, profile)
            self.assertIn("Bdrive source 0 V=if(time<", text)
            self.assertIn("L1 n0 n1 2.5e-7 Rser=0 IC=0", text)
            self.assertIn("C0 n0 0 5e-11 IC=0", text)
            self.assertIn(".save V(n0) V(n1)", text)
            self.assertNotIn("numthreads", text)
            self.assertIn("gfarad=0 gshunt=0 cshunt=0", text)
        with self.assertRaises(ValueError):
            line_netlist("R1 a 0 100\n.end", line)

    def test_rejects_nonfinite_netlist_and_unsupported_case(self):
        with self.assertRaises(ValueError):
            number(float("nan"))
        with self.assertRaises(ValueError):
            circuit_netlist(fixture("unknown"), "dc")
        with self.assertRaises(ValueError):
            circuit_netlist(fixture(), "hb")

    def test_stale_output_is_not_accepted(self):
        job = Job("test", "dc", "test\n.end\n", ["a"], None, np.array([[0.0]]), 1e-9, 0, "test")
        RESULTS.mkdir(exist_ok=True)
        with TemporaryDirectory(dir=RESULTS, prefix="unittest-ltspice-") as directory:
            path = Path(directory) / "job.cir"
            path.with_suffix(".raw").write_bytes(b"stale")
            path.with_suffix(".log").write_bytes(b"Total elapsed time: 0.001 seconds.")
            with patch("ltspice.subprocess.run") as run:
                run.return_value.returncode = 0
                with self.assertRaisesRegex(RuntimeError, "fresh log and waveform"):
                    run_job(DEFAULT_EXECUTABLE, job, path, 1)
            self.assertFalse(path.with_suffix(".raw").exists())
            self.assertFalse(path.with_suffix(".log").exists())

    def test_plot_grid_mismatch_is_rejected(self):
        with TemporaryDirectory() as directory:
            first, second = Path(directory) / "first.csv", Path(directory) / "second.csv"
            first.write_text("time_s,a\n0,0\n1,1\n")
            second.write_text("time_s,a\n0,0\n2,1\n")
            with self.assertRaisesRegex(ValueError, "grids/shapes differ"):
                matched_waveforms(first, second)
            second.write_text("time_s,a\n0,0\n1,nan\n")
            with self.assertRaisesRegex(ValueError, "invalid saved waveform"):
                matched_waveforms(first, second)

    def test_report_only_preserves_results_and_does_not_simulate(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            output = root / "benchmark"
            output.mkdir()
            (root / "references.toml").write_text("cases=[]\n")
            result = {
                "line": {"ltspice_profile": "benchmark"},
                "environment": {"ltspice_version": "17.0.42"},
                "summary": [], "periodic_checks": [],
            }
            result_path = output / "results.json"
            original = json.dumps(result).encode()
            result_path.write_bytes(original)
            with patch("ltspice.subprocess.run") as run, patch("ltspice.write_report") as report:
                regenerate_report(root)
                run.assert_not_called()
                report.assert_called_once_with(output, [], [],
                    {"cases": [], "line": result["line"], "ltspice_version": "17.0.42"}, root)
            self.assertEqual(result_path.read_bytes(), original)

    def test_saved_waveforms_render_four_accessible_svg_plots(self):
        cases = [fixture(name) for name in ("native_rc", "native_rlc", "lossy_capacitor",
            "nonlinear_capacitor", "diode_diffusion")]
        candidates = [{"states": 31, "seconds": 0.05}]
        references = {"cases": cases, "line": {"sections": 1000, "candidates": candidates}}
        summary = [{"case": name, "analysis": "td", "tolerance_v": 2e-5,
            "julia_warm_seconds": 0.01, "ltspice_median_simulator_seconds": 0.02,
            "ltspice_median_wall_seconds": 0.1}
            for name in [case["name"] for case in cases] + ["transmission_line"]]
        with TemporaryDirectory() as directory:
            root, output = Path(directory), Path(directory) / "benchmark"
            output.mkdir()
            for case in cases:
                name = case["name"]
                data = "time_s,a\n0,0\n0.003,0.1\n0.006,0.2\n"
                (root / f"{name}_td.csv").write_text(data)
                (root / f"{name}_periodic.csv").write_text(data)
                (output / f"ltspice_{name}_td.csv").write_text(data)
            line_data = "time_s,n0,n500,n1000\n0,0,0,0\n3e-8,0.1,0.2,0.3\n7e-8,0,0,0\n"
            (root / "line_td.csv").write_text(line_data)
            (root / "line_krylov_1.csv").write_text(line_data)
            (output / "ltspice_transmission_line_td.csv").write_text(line_data)
            plots = report_plots(output, root, references, summary)
            self.assertEqual(set(plots), {"line", "circuits", "timings"})
            self.assertEqual(sum(text.count('<svg role="img"') for text in plots.values()), 4)
            for path in output.glob("*.svg"):
                svg = ET.parse(path).getroot()
                self.assertEqual(svg.tag, "{http://www.w3.org/2000/svg}svg")
                self.assertIn("Download SVG", "".join(plots.values()))
            self.assertEqual(len(list(output.glob("*.svg"))), 4)


def registry_fixture():
    return {
        "name": "rc_small", "cir": "V1 s 0 DC 1 AC 1 PULSE(0 1 0 1n 1n 1 2)\nR1 s a 100\nC1 a 0 1u\n",
        "probes": ["a"], "analyses": ["dc", "ac", "td"], "frequency_hz": [100.0, 1000.0, 10000.0],
        "time_s": [0.0, 0.0005, 0.001], "controls": {"maxstep": 1e-5, "reltol": 1e-9, "atol": 1e-11},
        "initial_conditions": {"C1": 0.0}, "uic": True,
    }


class ComparisonTests(unittest.TestCase):
    def setUp(self):
        RESULTS.mkdir(exist_ok=True)
        self.workspace = TemporaryDirectory(dir=RESULTS, prefix="unittest-comparison-")
        self.directory = Path(self.workspace.name)

    def tearDown(self):
        self.workspace.cleanup()

    def test_standalone_cold_request_has_one_analysis_and_no_warm_samples(self):
        case = registry_fixture()
        controls = {"reltol": 1e-9, "atol": 1e-11}
        def cold_command(command, directory, timeout):
            with Path(command[-1]).open("rb") as file:
                request = tomllib.load(file)
            self.assertEqual(request["measurement_mode"], "cold")
            self.assertEqual(request["repetitions"], 1)
            data = {"status": "ok", "case": case["name"], "analysis": "dc",
                    "profile": "candidate", "repetitions": 1, "measurement_mode": "cold",
                    "observations": 1, "first_seconds": 0.1, "waveform": "waveform.csv"}
            (directory / "waveform.csv").write_text("grid,a\n0,1\n")
            (directory / "result.toml").write_text(
                request_text(data) + "\n[effectivecontrols]\n" + request_text(controls))
            return 0.7
        with patch("compare.command_run", side_effect=cold_command):
            result = compare.cold_solve(Path("fake"), case, "dc", self.directory, 1, controls)
        self.assertEqual(result["cold_wall_seconds"], 0.7)
        self.assertNotIn("warm_seconds", result)
        self.assertNotIn("samples_seconds", result)
        path = self.directory / "result.toml"
        path.write_text(path.read_text().replace("observations = 1", "observations = true"))
        with self.assertRaises(InvalidOutput):
            compare.read_solve_result(case, "dc", self.directory, 1, controls, "candidate", 0.7,
                                      cold_only=True)

    def test_matching_uses_a_separate_cold_process_once_per_selected_control(self):
        case = registry_fixture()
        case["single_cold_supported"] = True
        executable = self.directory / "fake-lt"
        executable.touch()
        reference = {"values": np.array([[1.0]]), "kind": "analytic", "verified": True,
                     "absolute_bound": 0.0, "normalized_bound": 0.0}
        waveform = Waveform(np.array([0.0]), np.array([[1.000009]]))
        warm = {"waveform_data": waveform, "cold_wall_seconds": 3.0,
                "measurement_mode": "warm", "first_seconds": 0.2, "warm_seconds": 0.01,
                "method": "test", "effectivecontrols": {}, "requested_controls": {}}
        cold = {"waveform_data": waveform, "cold_wall_seconds": 0.7, "first_seconds": 0.1}
        timing = {"lt_warm_logged_seconds": 0.02, "lt_warm_wall_seconds": 0.04}
        with patch("compare.build_reference", return_value=reference), \
                patch("compare.solve", return_value=warm), \
                patch("compare.cold_solve", return_value=cold) as cold_run, \
                patch("compare.lt_observations", return_value=(timing, np.array([[[1.00001]]]))):
            rows, candidates = compare.comparison(Path("fake"), executable, case, "dc",
                                                  self.directory, self.directory, 1, 1, (0.5, 2))
        cold_run.assert_called_once()
        self.assertEqual({row["status"] for row in rows}, {"matched"})
        self.assertTrue(all(row["julia_cold_wall_seconds"] == 0.7 for row in rows))
        self.assertTrue(all(row["julia_process_wall_seconds"] == 3.0 for row in rows))
        self.assertEqual(candidates[0]["julia_cold_scope"],
                         "fresh process; exactly one analysis; no warmup or repetitions")

    def batch_entry(self, request, index, size, *, status="ok", value=1.000009, shared=True):
        output = Path(request["output"])
        data = {"status": status, "case": request["case"], "analysis": request["analysis"],
                "profile": request["profile"], "repetitions": request["repetitions"],
                "batch_index": index, "batch_size": size, "shared_process": shared,
                "per_request_cold_available": False, "first_observed_scope": "shared process; JIT reuse"}
        if status != "ok":
            data["reason"] = "Newton did not converge"
            (output / "result.toml").write_text(request_text(data))
            return
        grid = registry_fixture()["time_s"]
        (output / "waveform.csv").write_text(
            "time_s,a\n" + "".join(f"{time_value:.17g},{value:.17g}\n" for time_value in grid))
        data.update(warm_seconds=0.01, first_seconds=0.05, samples_seconds=[0.01] * request["repetitions"],
                    build_seconds=0.003, method="fixed_step_trapezoidal", waveform="waveform.csv")
        controls = {key: request[key] for key in ("maxstep", "reltol", "atol") if key in request}
        keywords = {("rtol" if key == "reltol" else key): val for key, val in controls.items()}
        text = (request_text(data) + "\n[effective_controls]\n" + request_text({**controls, "adaptive": False})
                + "\n[effective_controls.solver_keywords]\n" + request_text(keywords))
        (output / "result.toml").write_text(text)

    def batch_command(self, command, directory, timeout, *, first_status="ok", shared=True):
        self.assertIn("--startup-file=no", command)
        with Path(command[-1]).open("rb") as file:
            batch = tomllib.load(file)
        requests = batch["requests"]
        records = []
        for index, request in enumerate(requests, 1):
            status = first_status if index == 1 else "ok"
            self.batch_entry(request, index, len(requests), status=status, shared=shared)
            records.append({key: request[key] for key in ("case", "analysis", "output")}
                           | {"index": index, "status": status})
        text = request_text({"status": "completed", "process_internal_seconds": 0.2,
                             "cold_scope": "entire batch process once"})
        text += "".join("\n[[requests]]\n" + request_text(record) for record in records)
        (Path(batch["output"]) / "batch.toml").write_text(text)
        return 1.5

    def test_batch_request_serializer_roundtrip_rejects_duplicates_and_nonfinite_values(self):
        requests = [{"case": "rc", "analysis": "td", "output": str(self.directory / f"case_{index}"),
                     "repetitions": 2, "profile": "candidate", "maxstep": 1e-5 / (index + 1)}
                    for index in range(2)]
        path = self.directory / "request.toml"
        write_batch_request(path, requests, self.directory)
        parsed = tomllib.loads(path.read_text())
        self.assertEqual(parsed["requests"], requests)
        self.assertEqual(parsed["output"], str(self.directory))
        with self.assertRaises(ValueError):
            write_batch_request(path, [requests[0], requests[0]], self.directory)
        with self.assertRaises(ValueError):
            write_batch_request(path, [{**requests[0], "maxstep": math.nan}], self.directory)

    def test_allow_large_is_explicit_and_forwarded_to_references_candidates_and_batches(self):
        case = registry_fixture()
        for profile in ("reference", "candidate"):
            request = compare.prepare_request(case, "td", self.directory / profile, 1,
                                              case["controls"], profile)
            self.assertIs(request["allow_large"], False)
        case["allow_large"] = True
        for profile in ("reference", "candidate"):
            request = compare.prepare_request(case, "td", self.directory / profile, 1,
                                              case["controls"], profile)
            self.assertIs(request["allow_large"], True)
        def allowed(command, directory, timeout):
            with Path(command[-1]).open("rb") as file:
                batch = tomllib.load(file)
            self.assertTrue(all(request["allow_large"] is True for request in batch["requests"]))
            return self.batch_command(command, directory, timeout)
        with patch("compare.command_run", side_effect=allowed):
            _, summary = compare.solve_batch(Path("fake"), case, "td", self.directory, 1, 1,
                                             compare.candidate_controls(case, "td")[:2])
        self.assertEqual(summary["status"], "completed")

    def test_batch_uses_one_process_and_never_assigns_per_level_external_cold_time(self):
        controls = compare.candidate_controls(registry_fixture(), "td")[:2]
        with patch("compare.command_run", side_effect=self.batch_command) as command:
            results, summary = compare.solve_batch(Path("fake"), registry_fixture(), "td", self.directory,
                                                    2, 1, controls)
        command.assert_called_once()
        self.assertEqual(summary["external_wall_seconds"], 1.5)
        self.assertEqual(summary["completed"], 2)
        self.assertEqual(summary["status"], "completed")
        for result in results:
            self.assertIsNone(result["cold_wall_seconds"])
            self.assertEqual(result["warm_seconds"], 0.01)
            self.assertEqual(result["process_scope"], "shared_process_batch")

    def test_batch_timeout_keeps_fresh_completed_entries_and_rejects_stale_suffix(self):
        controls = compare.candidate_controls(registry_fixture(), "td")[:2]
        second = self.directory / "candidate_1"
        second.mkdir()
        (second / "result.toml").write_text('status="ok"\n')
        (second / "waveform.csv").write_text("stale")
        batch_directory = self.directory / "candidate_batch"
        batch_directory.mkdir()
        (batch_directory / "batch.toml").write_text('status="completed"\n')
        def timeout(command, directory, limit):
            with Path(command[-1]).open("rb") as file:
                batch = tomllib.load(file)
            self.assertFalse((second / "result.toml").exists())
            self.assertFalse((second / "waveform.csv").exists())
            self.assertFalse((batch_directory / "batch.toml").exists())
            self.batch_entry(batch["requests"][0], 1, 2)
            raise compare.RunFailure("timeout", "deadline exceeded", wall_seconds=1.2)
        with patch("compare.command_run", side_effect=timeout):
            results, summary = compare.solve_batch(Path("fake"), registry_fixture(), "td", self.directory,
                                                    1, 1, controls)
        self.assertEqual([result["status"] for result in results], ["completed", "timeout"])
        self.assertIn("not completed", results[1]["detail"])
        self.assertEqual(summary["status"], "timeout")
        self.assertEqual(summary["external_wall_seconds"], 1.2)
        self.assertIsNone(results[0]["cold_wall_seconds"])

    def test_batch_preserves_typed_solver_failure_and_shared_scope_validation(self):
        controls = compare.candidate_controls(registry_fixture(), "td")[:2]
        def failed(command, directory, timeout):
            return self.batch_command(command, directory, timeout, first_status="solver_failed")
        with patch("compare.command_run", side_effect=failed):
            results, summary = compare.solve_batch(Path("fake"), registry_fixture(), "td", self.directory,
                                                    1, 1, controls)
        self.assertEqual([result["status"] for result in results], ["solver_failed", "completed"])
        self.assertIn("Newton", results[0]["detail"])
        self.assertEqual(summary["status"], "completed_with_errors")
        def wrong_scope(command, directory, timeout):
            return self.batch_command(command, directory, timeout, shared=False)
        with patch("compare.command_run", side_effect=wrong_scope):
            results, summary = compare.solve_batch(Path("fake"), registry_fixture(), "td", self.directory,
                                                    1, 1, controls)
        self.assertEqual({result["status"] for result in results}, {"invalid_output"})
        self.assertEqual(summary["status"], "invalid_output")

    def test_batch_matching_and_report_record_aggregate_wall_only_once(self):
        case = registry_fixture()
        executable = self.directory / "fake-lt"
        executable.touch()
        reference = {"values": np.ones((1, 3)), "kind": "analytic", "verified": True,
                     "absolute_bound": 0, "normalized_bound": 0}
        timing = {"lt_warm_logged_seconds": 0.03, "lt_warm_wall_seconds": 0.4}
        batches = []
        with patch("compare.command_run", side_effect=self.batch_command), \
                patch("compare.build_reference", return_value=reference), \
                patch("compare.lt_observations", return_value=(timing, np.full((1, 1, 3), 1.00001))):
            rows, candidates = compare.comparison(Path("fake"), executable, case, "td", self.directory,
                                                  self.directory, 1, 1, (0.5, 2),
                                                  batch_candidates=True, batch_records=batches)
        self.assertEqual(len(batches), 1)
        self.assertEqual({row["status"] for row in rows}, {"matched"})
        for row in rows:
            self.assertIsNone(row["julia_cold_wall_seconds"])
            self.assertNotIn("lt_wall_over_julia_cold", row)
            self.assertAlmostEqual(row["lt_logged_over_julia_warm"], 3)
        report_directory = self.directory / "report"
        compare.write_reports(report_directory, rows, candidates, ["python", "compare.py", "--batch-candidates"],
                              {}, None, batches=batches)
        with (report_directory / "batches.csv").open(newline="") as file:
            recorded = list(csv.DictReader(file))
        self.assertEqual(len(recorded), 1)
        self.assertEqual(recorded[0]["external_wall_seconds"], "1.5")
        with (report_directory / "report.csv").open(newline="") as file:
            reported = list(csv.DictReader(file))
        self.assertTrue(all(row["julia_cold_wall_seconds"] == "" for row in reported))
        self.assertNotIn("external_wall_seconds", reported[0])

    def test_validated_toml_roundtrip_and_nonfinite_controls(self):
        path = self.directory / "request.toml"
        values = {"case": 'quote"\\fixture', "analysis": "td", "output": str(self.directory),
                  "repetitions": 2, "maxstep": 1e-9, "profile": "candidate", "uic": True}
        write_request(path, values)
        self.assertEqual(tomllib.loads(path.read_text()), values)
        for invalid in (math.nan, math.inf, -math.inf):
            with self.assertRaises(ValueError):
                write_request(path, {"maxstep": invalid})
            case = registry_fixture()
            case["controls"]["maxstep"] = invalid
            with self.assertRaises(ValueError):
                physical_netlist(case, "td", "default", self.directory)
        for name in ("../evil", "/abs", "a/b", "a..b", ""):
            with self.assertRaises(ValueError):
                safe_name(name)

    def test_log_float_units_utf_boms_and_fatal_status(self):
        text = "Total elapsed time: 1.25e+0 milliseconds.\nmethod = trap\n"
        for encoding in ("utf-8-sig", "utf-16", "utf-16-le", "utf-16-be"):
            metrics = parse_log(text.encode(encoding))
            self.assertAlmostEqual(metrics["simulator_seconds"], 0.00125)
        for text in ("Total elapsed time: -1 seconds.", "Total elapsed time: 1e999 seconds.",
                     "Fatal error: singular\nTotal elapsed time: 1 seconds.",
                     "Error: unsupported element\nTotal elapsed time: 1 seconds."):
            with self.assertRaises(RuntimeError):
                parse_log(text.encode())
        self.assertEqual(number(1e-9), "1.0000000000000001e-09")

    def test_common_grid_validation_complex_interpolation_and_no_extrapolation(self):
        waveform = Waveform(np.array([0.0, 1.0]), np.array([[1 + 2j, 3 + 6j]]))
        np.testing.assert_allclose(waveform.on_grid(np.array([0.5])), [[2 + 4j]])
        for grid in ([-1e-16, 0.5], [0.5, 1.00001], [0.5, 0.5], [math.nan], []):
            with self.assertRaises(InvalidOutput):
                waveform.on_grid(np.array(grid))
        for axis in ([0.0, 0.0], [1.0, 0.0], [0.0, math.nan]):
            with self.assertRaises(RuntimeError):
                resample(np.array(axis), np.array([[0.0, 1.0]]), np.array([0.5]))

    def test_waveform_csv_complex_and_dc_contract(self):
        path = self.directory / "waveform.csv"
        path.write_text("frequency,a_real,a_imag\n100,1,2\n1000,2,-3\n", encoding="utf-8-sig")
        waveform = read_waveform(path, ["a"], "ac")
        np.testing.assert_allclose(waveform.values, [[1 + 2j, 2 - 3j]])
        for invalid in ("frequency,a_real\n100,1\n", "time,a\n0,nan\n",
                        "time,a\n0,1\n0,2\n", "time,a\n1,2\n", 'time,a\n0,"unclosed\n'):
            path.write_text(invalid)
            with self.assertRaises(InvalidOutput):
                read_waveform(path, ["a"], "dc")
        path.write_bytes("time,a\n0,2\n".encode("utf-16"))
        with self.assertRaises(InvalidOutput):
            read_waveform(path, ["a"], "dc")
        path.write_text("time,a\n0,2\n")
        self.assertEqual(read_waveform(path, ["a"], "dc").values[0, 0], 2)
        path.write_text("frequency_hz,a_real,a_imag\n-1,1,2\n100,2,3\n")
        with self.assertRaisesRegex(InvalidOutput, "frequencies"):
            read_waveform(path, ["a"], "ac")

    def test_physical_absolute_relative_and_complex_component_errors(self):
        metrics = error_metrics(np.array([[2 + 4j]]), np.array([[1 + 2j]]), 0.1, 0.2)
        self.assertAlmostEqual(metrics["absolute_error"], math.sqrt(5))
        self.assertEqual(metrics["real_absolute_error"], 1)
        self.assertEqual(metrics["imag_absolute_error"], 2)
        self.assertAlmostEqual(metrics["relative_error"], 1)
        self.assertAlmostEqual(metrics["normalized_error"], math.sqrt(5) / (0.1 + 0.2 * math.sqrt(5)))
        zero = error_metrics(np.array([[0.1]]), np.array([[0.0]]), 0.1, 0.2)
        self.assertTrue(math.isnan(zero["relative_error"]))
        for invalid in (np.array([[math.nan]]), np.array([[math.inf]]), np.array([[]])):
            with self.assertRaises(InvalidOutput):
                error_metrics(invalid, np.array([[1.0]]), 0.1, 0.2)

    def test_matching_never_uses_failed_or_unverified_or_zero_target(self):
        candidates = [{"status": "solver_failed", "normalized_error": 1.0},
                      {"status": "completed", "normalized_error": 0.9, "index": 1},
                      {"status": "completed", "normalized_error": 5.0, "index": 2}]
        chosen, status = matched_candidate(candidates, 1.0, 0.5, 2, True)
        self.assertEqual((chosen["index"], status), (1, "matched"))
        for target, verified, expected in ((1.0, False, "unverified_reference"),
                                          (0.0, True, "no_match"), (20, True, "no_match")):
            self.assertEqual(matched_candidate(candidates, target, 0.5, 2, verified), (None, expected))

    def test_registry_netlist_default_tight_initial_conditions_and_grids(self):
        case = registry_fixture()
        default = physical_netlist(case, "td", "default", self.directory)
        self.assertIn("1u IC=0.0", default)
        case["initial"] = case.pop("initial_conditions")
        self.assertIn("1u IC=0.0", physical_netlist(case, "td", "default", self.directory))
        self.assertIn(" UIC\n", default)
        self.assertNotIn("reltol=", default)
        self.assertIn("gfarad=0 gshunt=0 cshunt=0", default)
        self.assertIn("reltol=", physical_netlist(case, "td", "tight", self.directory))
        self.assertNotIn("IC=", physical_netlist(case, "ac", "default", self.directory))
        self.assertIn(".ac dec 1", physical_netlist(case, "ac", "default", self.directory))
        case["frequency_hz"] = [100.0, 222.0, 1000.0]
        with self.assertRaises(UnsupportedCase):
            physical_netlist(case, "ac", "default", self.directory)
        with self.assertRaises(UnsupportedCase):
            physical_netlist(case, "hb", "default", self.directory)
        case["cir"] += ".end\n"
        with self.assertRaises(UnsupportedCase):
            physical_netlist(case, "dc", "default", self.directory)

    def test_structured_zero_storage_initial_metadata_and_ideal_inductor_mapping(self):
        case = registry_fixture()
        case.pop("initial_conditions")
        case["initial"] = {"convention": "zero_storage", "uic": True,
                           "storage": {"capacitor_voltage": [0.0], "inductor_current": {"L1": 0}}}
        case["cir"] += "L1 s b 1m\n"
        transient = physical_netlist(case, "td", "default", self.directory)
        self.assertIn("C1 a 0 1u IC=0\n", transient)
        self.assertIn("L1 s b 1m Rser=0 IC=0\n", transient)
        self.assertNotIn("IC=", physical_netlist(case, "ac", "default", self.directory))
        case["initial"]["storage"] = {"capacitors": 1, "inductors": 1, "description": "zero initial energy"}
        self.assertIn("IC=0", physical_netlist(case, "td", "default", self.directory))
        case["cir"] = case["cir"].replace("C1 a 0 1u", "C1 a 0 1u IC=0.1")
        with self.assertRaises(UnsupportedCase):
            physical_netlist(case, "td", "default", self.directory)

    def test_optional_accuracy_policy_preserves_default_failure(self):
        job = Job("fixture", "dc", "test\n.end\n", ["a"], None, np.array([[0.0]]),
                  1e-9, 0.0, "test")
        path = self.directory / "job.cir"
        def run(*args, **kwargs):
            path.with_suffix(".raw").write_bytes(b"fresh")
            path.with_suffix(".log").write_bytes(b"Total elapsed time: 0.001 seconds.")
            return subprocess.CompletedProcess(args[0], 0, b"", b"")
        with patch("ltspice.subprocess.run", side_effect=run), \
                patch("ltspice.read_output", return_value=(None, np.array([[1.0]]))):
            with self.assertRaisesRegex(RuntimeError, "exceeds"):
                run_job(DEFAULT_EXECUTABLE, job, path, 1)
            metrics, values = run_job(DEFAULT_EXECUTABLE, job, path, 1, check_accuracy=False)
            self.assertEqual(metrics["error_v"], 1.0)
            self.assertEqual(values[0, 0], 1)

    def test_generic_ac_interpolates_complex_raw_without_changing_legacy_strict_grid(self):
        case = registry_fixture()
        grid = np.asarray(case["frequency_hz"])
        axis = np.array([100.0, 10000.0])
        values = np.array([[1 + 2j, 3 + 6j]])
        expected = Waveform(axis, values).on_grid(grid)
        job = Job(case["name"], "ac", "test\n.end\n", ["a"], grid, expected, 1e-9, 0, "test")
        def completed(command, **kwargs):
            path = Path(command[-1])
            path.with_suffix(".raw").write_bytes(b"fresh")
            path.with_suffix(".log").write_bytes(b"Total elapsed time: 0.001 seconds.")
            return subprocess.CompletedProcess(command, 0, b"", b"")
        with patch("ltspice.subprocess.run", side_effect=completed), \
                patch("ltspice.read_output", return_value=(axis, values)):
            with self.assertRaisesRegex(RuntimeError, "AC grid differs"):
                run_job(DEFAULT_EXECUTABLE, job, self.directory / "legacy.cir", 1)
            metrics, raw = run_job(DEFAULT_EXECUTABLE, job, self.directory / "raw.cir", 1,
                                   check_accuracy=False, resample_output=False)
            self.assertTrue(math.isnan(metrics["error_v"]))
            np.testing.assert_array_equal(metrics["output_axis"], axis)
            np.testing.assert_array_equal(raw, values)
            _, observed = compare.lt_observations(DEFAULT_EXECUTABLE, case, "ac", "default",
                                                 self.directory, self.directory, 1, 1, expected)
        self.assertEqual(observed.shape, (3, 1, 3))
        np.testing.assert_allclose(observed[0], expected)
        self.assertNotEqual(observed[0, 0, 1].imag, 0)
        with self.assertRaises(ValueError):
            run_job(DEFAULT_EXECUTABLE, job, self.directory / "unsafe.cir", 1, resample_output=False)
        with (self.directory / "default/samples.csv").open(newline="") as file:
            samples = list(csv.DictReader(file))
        self.assertEqual(samples[0]["error_v"], "0")
        self.assertNotIn("output_axis", samples[0])

    def test_julia_stale_guards_nonzero_exit_and_timeout(self):
        case = registry_fixture()
        for filename in ("result.toml", "waveform.csv"):
            (self.directory / filename).write_text("stale")
        with patch("compare.command_run", return_value=0.2):
            with self.assertRaisesRegex(InvalidOutput, "fresh result.toml"):
                compare.solve(Path("fake-julia"), case, "dc", self.directory, 1, 1,
                              {"reltol": 1e-9}, "candidate")
        self.assertFalse((self.directory / "waveform.csv").exists())
        with patch("compare.subprocess.run", return_value=subprocess.CompletedProcess(
                ["fake"], 1, b"physical nonconvergence", b"singular matrix")):
            with self.assertRaisesRegex(compare.RunFailure, "singular matrix") as caught:
                compare.command_run(["fake"], self.directory, 1)
            self.assertEqual(caught.exception.status, "solver_failed")
        with patch("compare.subprocess.run", side_effect=subprocess.TimeoutExpired(
                ["fake"], 1, output=b"partial", stderr=b"not completed")):
            with self.assertRaises(compare.RunFailure) as caught:
                compare.command_run(["fake"], self.directory, 1)
            self.assertEqual(caught.exception.status, "timeout")
        self.assertEqual((self.directory / "stdout.log").read_bytes(), b"partial")

    def test_reference_requires_actual_refinement_and_internal_warm_median(self):
        case = registry_fixture()
        def completed(command, directory, timeout):
            (directory / "waveform.csv").write_text("grid,a\n0,1\n")
            (directory / "result.toml").write_text(
                'warm_seconds = 0.3\nfirst_seconds = 1.2\nsamples_seconds = [0.2,0.4]\n'
                'method = "newton"\nwaveform = "waveform.csv"\n'
                '[effectivecontrols]\nreltol = 1e-9\n')
            return 2.5
        with patch("compare.command_run", side_effect=completed):
            result = compare.solve(Path("fake"), case, "dc", self.directory, 2, 1,
                                   {"reltol": 1e-9}, "candidate")
            self.assertEqual(result["cold_wall_seconds"], 2.5)
            self.assertEqual(result["warm_seconds"], 0.3)
            with self.assertRaisesRegex(InvalidOutput, "does not confirm"):
                compare.solve(Path("fake"), case, "dc", self.directory, 2, 1,
                              {"reltol": 1e-12}, "reference")

    def test_julia_children_disable_startup_and_report_actual_blas_threads(self):
        case = registry_fixture()
        def exported(command, directory, timeout):
            self.assertEqual(command[1], "--startup-file=no")
            (directory / "waveform.csv").write_text("grid,a\n0,1\n")
            (directory / "result.toml").write_text(
                'status="ok"\nwarm_seconds=0.01\nfirst_seconds=0.2\nsamples_seconds=[0.01]\n'
                'blas_threads=4\nmethod="baseline"\nwaveform="waveform.csv"\n'
                '[effectivecontrols]\nreltol=1e-9\natol=1e-11\n')
            return 1.0
        with patch("compare.command_run", side_effect=exported):
            result = compare.solve(Path("fake"), case, "dc", self.directory, 1, 1,
                                   {"reltol": 1e-9, "atol": 1e-11}, "candidate")
        self.assertEqual(compare.julia_fields(result)["julia_blas_threads"], 4)
        for operation in ("catalog", "solve"):
            self.assertEqual(compare.julia_command(Path("fake"), operation, "input")[1], "--startup-file=no")

    def test_legacy_report_does_not_assume_one_blas_thread(self):
        directory = self.directory / "legacy"
        directory.mkdir()
        summary = [{"case": "rc", "analysis": "dc", "julia_warm_seconds": 0.01,
                    "ltspice_median_simulator_seconds": 0.02, "ltspice_median_wall_seconds": 0.03,
                    "max_error_v": 1e-10, "repetitions": 1}]
        references = {"ltspice_version": "test", "julia_environment": {"blas_threads": 4},
                      "line": {"ltspice_controls": {}, "candidates": [], "sections": 1, "states": 2,
                               "ltspice_profile": "strict", "maxstep": 1e-6, "atol": 1e-9, "rtol": 1e-6}}
        legacy_write_report(directory, summary, [], references)
        self.assertIn("4; Python applies no BLAS-thread override", (directory / "report.html").read_text())
        self.assertNotIn("BLAS uses one thread", (directory / "report.html").read_text())
        references["julia_environment"] = {}
        legacy_write_report(directory, summary, [], references)
        self.assertIn("not reported", (directory / "report.html").read_text())

    def test_observed_controls_alias_is_preserved_and_missing_controls_still_fail(self):
        case = registry_fixture()
        def exported(command, directory, timeout):
            (directory / "waveform.csv").write_text("grid,a\n0,1\n")
            (directory / "result.toml").write_text(
                'status="ok"\nwarm_seconds=0.01\nfirst_seconds=0.2\nsamples_seconds=[0.01]\n'
                'method="baseline"\nwaveform="waveform.csv"\n'
                '[controls]\nreltol=1e-9\natol=1e-11\nintegration="fixed_step"\n'
                '[controls.solver_keywords]\nrtol=1e-9\natol=1e-11\n')
            return 1.0
        with patch("compare.command_run", side_effect=exported):
            result = compare.solve(Path("fake"), case, "dc", self.directory, 1, 1,
                                   {"reltol": 1e-9, "atol": 1e-11}, "candidate")
        self.assertEqual(result["controls_field"], "controls")
        self.assertEqual(result["effectivecontrols"]["solver_keywords"]["rtol"], 1e-9)
        self.assertEqual(compare.julia_fields(result)["julia_controls_field"], "controls")
        def missing(command, directory, timeout):
            exported(command, directory, timeout)
            text = (directory / "result.toml").read_text().split("[controls]", 1)[0]
            (directory / "result.toml").write_text(text)
            return 1
        with patch("compare.command_run", side_effect=missing):
            with self.assertRaisesRegex(InvalidOutput, "does not confirm"):
                compare.solve(Path("fake"), case, "dc", self.directory, 1, 1,
                              {"reltol": 1e-9, "atol": 1e-11}, "candidate")
        def contradicted(command, directory, timeout):
            exported(command, directory, timeout)
            text = (directory / "result.toml").read_text().replace(
                "[controls.solver_keywords]\nrtol=1e-9", "[controls.solver_keywords]\nrtol=1e-6")
            (directory / "result.toml").write_text(text)
            return 1
        with patch("compare.command_run", side_effect=contradicted):
            with self.assertRaisesRegex(InvalidOutput, "actual solver keyword"):
                compare.solve(Path("fake"), case, "dc", self.directory, 1, 1,
                              {"reltol": 1e-9, "atol": 1e-11}, "candidate")

    def test_final_schema_underscore_alias_tolerances_and_build_timing(self):
        case = registry_fixture()
        case["tolerances"] = {"dc": 1e-9, "ac": 1e-9, "td": 2e-5}
        self.assertEqual(compare.scales(case, "td"), (2e-5, 1e-6))
        case["tolerances"].update(error_atol=2e-9, error_reltol=4e-6)
        self.assertEqual(compare.scales(case, "td"), (2e-9, 4e-6))
        reference = {"verified": True, "absolute_bound": 0.1}
        self.assertEqual(compare.accuracy_status(0.5, reference, 1), "within_declared_tolerance")
        self.assertEqual(compare.accuracy_status(1.2, reference, 1), "outside_declared_tolerance")
        self.assertEqual(compare.accuracy_status(0.95, reference, 1),
                         "reference_uncertainty_overlaps_tolerance")
        self.assertEqual(compare.accuracy_status(0, {"verified": False}, 1), "unverified_reference")
        def exported(command, directory, timeout):
            (directory / "waveform.csv").write_text("grid,a\n0,1\n")
            (directory / "result.toml").write_text(
                'status="ok"\nwarm_seconds=0.01\nfirst_seconds=0.2\nsamples_seconds=[0.01]\n'
                'build_seconds=0.05\nmethod="baseline"\nwaveform="waveform.csv"\n'
                '[effective_controls]\nreltol=1e-9\natol=1e-11\n'
                '[effective_controls.solver_keywords]\nrtol=1e-9\natol=1e-11\n')
            return 1.0
        with patch("compare.command_run", side_effect=exported):
            result = compare.solve(Path("fake"), case, "dc", self.directory, 1, 1,
                                   {"reltol": 1e-9, "atol": 1e-11}, "candidate")
        self.assertEqual(result["controls_field"], "effective_controls")
        self.assertEqual(compare.julia_fields(result)["julia_build_seconds"], 0.05)

    def test_actual_keywords_confirm_controls_and_linear_newton_controls_are_explicitly_unused(self):
        case = registry_fixture()
        case["nonlinear"] = False
        def exported(command, directory, timeout):
            (directory / "waveform.csv").write_text("time_s,a\n0,0\n0.001,1\n")
            text = ('status="ok"\nwarm_seconds=0.01\nfirst_seconds=0.2\nsamples_seconds=[0.01]\n'
                    'method="fixed_step_trapezoidal"\nwaveform="waveform.csv"\n'
                    '[effective_controls]\nadaptive=false\nintegration="fixed_step"\n'
                    '[effective_controls.solver_keywords]\nmaxstep=0.000005\n')
            if case["nonlinear"]:
                text += "rtol=1e-9\natol=1e-11\n"
            (directory / "result.toml").write_text(text)
            return 1.0
        with patch("compare.command_run", side_effect=exported):
            result = compare.solve(Path("fake"), case, "td", self.directory, 1, 1,
                                   {"maxstep": 1e-5, "reltol": 1e-9, "atol": 1e-11}, "candidate")
        self.assertEqual(result["unused_controls"], ["reltol", "atol"])
        self.assertNotIn("reltol", result["effectivecontrols"])
        case["nonlinear"] = True
        with patch("compare.command_run", side_effect=exported):
            result = compare.solve(Path("fake"), case, "td", self.directory, 1, 1,
                                   {"maxstep": 1e-5, "reltol": 1e-9, "atol": 1e-11}, "candidate")
        self.assertEqual(result["unused_controls"], [])
        self.assertEqual(result["effectivecontrols"]["solver_keywords"]["rtol"], 1e-9)

    def test_unsupported_protocol_preserves_source_reason_and_does_not_require_waveform(self):
        def unsupported(command, directory, timeout):
            (directory / "result.toml").write_text(
                'status = "unsupported"\nreason = "PulseSource is unsupported by baseline"\n')
            return 0.2
        with patch("compare.command_run", side_effect=unsupported):
            with self.assertRaises(compare.RunFailure) as caught:
                compare.solve(Path("fake"), registry_fixture(), "td", self.directory, 1, 1,
                              {"maxstep": 1e-5}, "candidate")
        self.assertEqual(caught.exception.status, "unsupported")
        self.assertIn("PulseSource", str(caught.exception))
        self.assertFalse((self.directory / "waveform.csv").exists())

    def test_reports_escape_html_keep_failure_status_and_suppress_unmatched_ratios(self):
        rows = [{"case": "<script>|&", "analysis": "td", "lt_profile": "tight",
                 "status": "timeout", "detail": "<failed>\nnot completed"},
                {"case": "absent", "status": "julia_only_missing_lt"}]
        docs = self.directory / "generated.md"
        compare.write_reports(self.directory, rows, [], ["python", "compare.py"], {}, docs)
        document = (self.directory / "report.html").read_text()
        self.assertNotIn("<script>", document)
        self.assertIn("&lt;script&gt;", document)
        self.assertIn("timeout", document)
        self.assertIn("julia_only_missing_lt", document)
        with (self.directory / "report.csv").open(newline="") as file:
            reported = list(csv.DictReader(file))
        self.assertEqual(reported[0]["lt_logged_over_julia_warm"], "")
        self.assertEqual(reported[0]["lt_wall_over_julia_cold"], "")
        self.assertIn("&#124;", docs.read_text())
        first = docs.read_bytes()
        compare.write_reports(self.directory, rows, [], ["python", "compare.py"], {}, docs)
        self.assertEqual(first, docs.read_bytes())

    def test_missing_lt_is_distinct_from_failed_julia_and_unsupported(self):
        case = registry_fixture()
        reference = {"values": np.array([[1.0]]), "kind": "analytic", "verified": True,
                     "absolute_bound": 0, "normalized_bound": 0}
        result = {"waveform_data": Waveform(np.array([0.0]), np.array([[1.0]])),
                  "cold_wall_seconds": 1.0, "first_seconds": 0.3, "warm_seconds": 0.01,
                  "method": "test", "effectivecontrols": {},
                  "requested_controls": {"reltol": 1e-9}}
        with patch("compare.build_reference", return_value=reference), \
                patch("compare.solve", return_value=result):
            rows, _ = compare.comparison(Path("fake"), self.directory / "no-lt", case, "dc",
                                         self.directory, self.directory, 1, 1, (0.5, 2))
        self.assertEqual(rows[0]["status"], "julia_only_missing_lt")
        self.assertNotIn("lt_logged_over_julia_warm", rows[0])
        with patch("compare.build_reference", return_value=reference), \
                patch("compare.solve", side_effect=compare.RunFailure("solver_failed", "singular")):
            rows, _ = compare.comparison(Path("fake"), self.directory / "no-lt", case, "dc",
                                         self.directory, self.directory, 1, 1, (0.5, 2))
        self.assertEqual(rows[0]["status"], "solver_failed")
        rows, _ = compare.comparison(Path("fake"), self.directory / "no-lt", case, "hb",
                                     self.directory, self.directory, 1, 1, (0.5, 2))
        self.assertEqual(rows[0]["status"], "unsupported_case")

    def test_catalog_unsupported_capability_is_explicit_and_does_not_launch_known_failed_case(self):
        case = registry_fixture()
        case["capabilities"] = {"dc": "supported", "ac": "supported", "td": "unsupported",
                                "td_reason": "PulseSource unsupported by baseline"}
        with patch("compare.build_reference") as reference, patch("compare.solve") as solve:
            rows, candidates = compare.comparison(Path("fake"), self.directory / "no-lt", case, "td",
                                                  self.directory, self.directory, 1, 1, (0.5, 2))
        reference.assert_not_called()
        solve.assert_not_called()
        self.assertEqual(rows[0]["status"], "unsupported")
        self.assertIn("PulseSource", rows[0]["detail"])
        self.assertEqual(candidates, [])
        self.assertNotIn("lt_logged_over_julia_warm", rows[0])

    def test_candidate_failures_never_become_matched_successes(self):
        case = registry_fixture()
        executable = self.directory / "fake-lt"
        executable.touch()
        reference = {"values": np.array([[1.0]]), "kind": "analytic", "verified": True,
                     "absolute_bound": 0, "normalized_bound": 0}
        with patch("compare.build_reference", return_value=reference), \
                patch("compare.solve", side_effect=compare.RunFailure("solver_failed", "nonconverged")), \
                patch("compare.lt_observations", return_value=({}, np.array([[[1.00001]]]))):
            rows, candidates = compare.comparison(Path("fake"), executable, case, "dc",
                                                  self.directory, self.directory, 1, 1, (0.5, 2))
        self.assertEqual({c["status"] for c in candidates}, {"solver_failed"})
        self.assertEqual({row["status"] for row in rows}, {"solver_failed"})
        for row in rows:
            self.assertNotIn("lt_logged_over_julia_warm", row)

    def test_matched_report_includes_actual_errors_and_distinct_timing_scopes(self):
        case = registry_fixture()
        executable = self.directory / "fake-lt"
        executable.touch()
        reference = {"values": np.array([[1.0]]), "kind": "analytic", "verified": True,
                     "absolute_bound": 0, "normalized_bound": 0}
        result = {"waveform_data": Waveform(np.array([0.0]), np.array([[1.000009]])),
                  "cold_wall_seconds": 2.0, "first_seconds": 0.2, "warm_seconds": 0.01,
                  "method": "test", "effectivecontrols": {"reltol": 1e-9},
                  "requested_controls": {"reltol": 1e-9}}
        timing = {"lt_warm_logged_seconds": 0.03, "lt_warm_wall_seconds": 0.4,
                  "lt_first_logged_seconds": 0.06, "lt_first_wall_seconds": 0.8}
        with patch("compare.build_reference", return_value=reference), \
                patch("compare.solve", return_value=result), \
                patch("compare.lt_observations", return_value=(timing, np.array([[[1.00001]]]))):
            rows, _ = compare.comparison(Path("fake"), executable, case, "dc",
                                         self.directory, self.directory, 1, 1, (0.5, 2))
        self.assertEqual({row["status"] for row in rows}, {"matched"})
        self.assertAlmostEqual(rows[0]["julia_absolute_error"], 9e-6)
        self.assertAlmostEqual(rows[0]["error_ratio"], 0.9)
        self.assertAlmostEqual(rows[0]["lt_logged_over_julia_warm"], 3)
        self.assertAlmostEqual(rows[0]["lt_wall_over_julia_cold"], 0.2)
        self.assertEqual(rows[0]["julia_cold_wall_seconds"], 2)
        self.assertEqual(rows[0]["lt_first_wall_seconds"], 0.8)

    def test_direct_linear_candidate_does_not_invent_tolerance_sweep_effect(self):
        case = registry_fixture()
        self.assertEqual(len(compare.candidate_controls(case, "dc")), 1)
        self.assertEqual(len(compare.candidate_controls(case, "ac")), 1)
        case["candidate_strategy"] = {"dc": "direct", "ac": "residual"}
        self.assertEqual(len(compare.candidate_controls(case, "dc")), 1)
        self.assertEqual(len(compare.candidate_controls(case, "ac")), 5)
        executable = self.directory / "fake-lt"
        executable.touch()
        reference = {"values": np.array([[1.0]]), "kind": "analytic", "verified": True,
                     "absolute_bound": 0, "normalized_bound": 0}
        result = {"waveform_data": Waveform(np.array([0.0]), np.array([[1.0]])),
                  "cold_wall_seconds": 2.0, "first_seconds": 0.2, "warm_seconds": 0.01,
                  "method": "direct linear", "effectivecontrols": {"reltol": 1e-9, "reltol_semantics": "unused"},
                  "requested_controls": {"reltol": 1e-9}}
        with patch("compare.build_reference", return_value=reference), \
                patch("compare.solve", return_value=result) as solve, \
                patch("compare.lt_observations", return_value=({}, np.array([[[1.00001]]]))):
            rows, candidates = compare.comparison(Path("fake"), executable, case, "dc",
                                                  self.directory, self.directory, 1, 1, (0.5, 2))
        self.assertEqual(solve.call_count, 1)
        self.assertEqual(len(candidates), 1)
        self.assertEqual(rows[0]["candidate_strategy"], "direct")
        self.assertEqual(rows[0]["direct_solver_accuracy_status"], "measured_verified_reference")
        self.assertEqual(rows[0]["julia_absolute_error"], 0)
        self.assertEqual(rows[0]["julia_cold_wall_seconds"], 2)
        self.assertEqual(rows[0]["status"], "no_match")
        self.assertFalse(rows[0]["sweep_bracketed"])
        self.assertNotIn("lt_logged_over_julia_warm", rows[0])

    def test_lte_strategy_sweeps_real_reltol_with_fixed_cap_and_absolute_tolerance(self):
        case = registry_fixture()
        case["candidate_strategy"] = {"td": "lte"}
        with self.assertRaises(UnsupportedCase):
            compare.candidate_controls(case, "td")
        case["controls"]["adaptive_supported"] = True
        controls = compare.candidate_controls(case, "td")
        self.assertEqual(len(controls), 7)
        np.testing.assert_allclose([item["reltol"] for item in controls],
                                   case["controls"]["reltol"] * np.array([8, 4, 2, 1, 0.5, 0.25, 0.125]))
        self.assertEqual({item["maxstep"] for item in controls}, {case["controls"]["maxstep"]})
        self.assertEqual({item["atol"] for item in controls}, {case["controls"]["atol"]})
        case["controls"]["adaptive_supported"] = False
        with self.assertRaises(UnsupportedCase):
            compare.candidate_controls(case, "td")

    def test_lte_candidate_requires_actual_adaptive_mode_and_reports_lte_semantics(self):
        case = registry_fixture()
        case["candidate_strategy"] = {"td": "lte"}
        case["controls"]["adaptive_supported"] = True
        active = [True]
        def exported(command, directory, timeout):
            (directory / "waveform.csv").write_text("time_s,a\n0,0\n0.001,1\n")
            data = {"status": "ok", "warm_seconds": 0.01, "first_seconds": 0.2,
                    "samples_seconds": [0.01], "method": "adaptive", "waveform": "waveform.csv"}
            controls = {"adaptive": active[0], "maxstep": 1e-5, "reltol": 1e-9, "atol": 1e-11}
            controls["tolerance_semantics"] = "old baseline Newton label"
            keywords = ({"reltol": 1e-9, "abstol": 1e-11, "vntol": 1e-11}
                        if active[0] else {"rtol": 1e-9, "atol": 1e-11})
            (directory / "result.toml").write_text(
                request_text(data) + "\n[effectivecontrols]\n" + request_text(controls)
                + "\n[effectivecontrols.solver_keywords]\n" + request_text(keywords))
            return 1.0
        with patch("compare.command_run", side_effect=exported):
            result = compare.solve(Path("fake"), case, "td", self.directory, 1, 1,
                                   {"maxstep": 1e-5, "reltol": 1e-9, "atol": 1e-11}, "candidate")
        semantics = compare.julia_fields(result)["julia_tolerance_semantics"]
        self.assertIn("LTE", semantics)
        self.assertNotIn("Newton", semantics)
        active[0] = False
        with patch("compare.command_run", side_effect=exported):
            with self.assertRaisesRegex(InvalidOutput, "actual adaptive"):
                compare.solve(Path("fake"), case, "td", self.directory, 1, 1,
                              {"maxstep": 1e-5, "reltol": 1e-9, "atol": 1e-11}, "candidate")

    def test_two_step_reference_labels_bound_and_confirms_refined_requests(self):
        case = registry_fixture()
        calls = []
        def refined(julia, case, analysis, directory, repetitions, timeout, controls, profile):
            calls.append(controls)
            value = 1.0 if len(calls) == 1 else 1.000000001
            return {"waveform_data": Waveform(np.asarray(case["time_s"]),
                                             np.array([[value] * len(case["time_s"])]))}
        with patch("compare.solve", side_effect=refined):
            reference = compare.build_reference(Path("fake"), case, "td", self.directory, 1,
                                                1e-9, 1e-6, self.directory)
        self.assertIn("empirical", reference["kind"])
        self.assertGreater(reference["absolute_bound"], 0)
        self.assertTrue(reference["verified"])
        self.assertEqual(calls[0]["maxstep"], 2 * calls[1]["maxstep"])
        self.assertEqual(calls[1]["maxstep"], case["controls"]["maxstep"] / 32)
        self.assertTrue(all(c["reltol"] <= 1e-11 for c in calls))

    def test_unconverged_reference_refines_before_verification(self):
        case = registry_fixture()
        calls = []
        def refined(julia, case, analysis, directory, repetitions, timeout, controls, profile):
            calls.append(controls)
            value = (1.0, 1.000001, 1.000001000001)[min(len(calls) - 1, 2)]
            return {"waveform_data": Waveform(np.asarray(case["time_s"]),
                                             np.array([[value] * len(case["time_s"])]))}
        with patch("compare.solve", side_effect=refined):
            reference = compare.build_reference(Path("fake"), case, "td", self.directory, 1,
                                                1e-9, 1e-6, self.directory)
        self.assertTrue(reference["verified"])
        self.assertEqual(reference["refinement_pairs"], 2)
        self.assertEqual(len(calls), 3)
        self.assertEqual(calls[-1]["maxstep"], case["controls"]["maxstep"] / 64)

    def test_reference_honors_declared_newton_floor_without_silent_clamping(self):
        case = registry_fixture()
        case["controls"].update(reference_reltol=1e-9, reference_atol=1e-11)
        calls = []
        def refined(julia, case, analysis, directory, repetitions, timeout, controls, profile):
            calls.append(controls)
            grid = np.asarray(case["time_s"] if analysis == "td" else [0.0])
            return {"waveform_data": Waveform(grid, np.array([[1.0] * len(grid)]))}
        with patch("compare.solve", side_effect=refined):
            compare.build_reference(Path("fake"), case, "td", self.directory, 1,
                                    1e-9, 1e-6, self.directory)
        self.assertTrue(all(c["reltol"] == 1e-9 and c["atol"] == 1e-11 for c in calls))
        self.assertEqual(calls[0]["maxstep"], 2 * calls[1]["maxstep"])
        calls.clear()
        with patch("compare.solve", side_effect=refined):
            compare.build_reference(Path("fake"), case, "dc", self.directory, 1,
                                    1e-9, 1e-6, self.directory)
        self.assertEqual(calls[1]["reltol"], 1e-9)
        self.assertEqual(calls[1]["atol"], 1e-11)
        self.assertAlmostEqual(calls[0]["reltol"], calls[1]["reltol"] * 10)

    def test_adaptive_reference_refines_lte_reltol_without_changing_cap_or_atol(self):
        case = registry_fixture()
        case["candidate_strategy"] = {"td": "lte"}
        case["controls"].update(adaptive_supported=True, reference_reltol=1e-7, reference_atol=1e-10)
        calls = []
        def refined(*args):
            calls.append(args[6])
            return {"waveform_data": Waveform(np.asarray(case["time_s"]), np.ones((1, 3))),
                    "effectivecontrols": {"adaptive": True}}
        with patch("compare.solve", side_effect=refined):
            reference = compare.build_reference(Path("fake"), case, "td", self.directory, 1,
                                                1e-9, 1e-6, self.directory)
        self.assertTrue(reference["verified"])
        self.assertEqual(reference["refinement_control"], "reltol")
        self.assertEqual(calls[0]["maxstep"], calls[1]["maxstep"])
        self.assertEqual(calls[0]["atol"], calls[1]["atol"])
        self.assertEqual(calls[0]["reltol"], 2 * calls[1]["reltol"])

    def test_reference_precision_goal_is_physical_but_matching_still_requires_target_confidence(self):
        case = registry_fixture()
        case["tolerances"] = {"td": 2e-5, "error_atol": 1e-12, "error_reltol": 1e-12}
        calls = []
        def refined(*args):
            calls.append(args)
            value = 1.0 if len(calls) == 1 else 1.00000001
            return {"waveform_data": Waveform(np.asarray(case["time_s"]), np.array([[value] * 3]))}
        with patch("compare.solve", side_effect=refined):
            reference = compare.build_reference(Path("fake"), case, "td", self.directory, 1,
                                                1e-12, 1e-12, self.directory)
        self.assertTrue(reference["verified"])
        self.assertEqual(len(calls), 2)
        self.assertAlmostEqual(reference["precision_goal_absolute"], 2e-7)
        self.assertGreater(reference["normalized_bound"], 0.01)
        target = 500.0
        verified_for_matching = reference["verified"] and reference["normalized_bound"] <= target * 0.1
        self.assertEqual(matched_candidate([{"status": "completed", "normalized_error": target}],
                                           target, 0.5, 2, verified_for_matching),
                         (None, "unverified_reference"))

    def test_unverified_reference_suppresses_ratios_despite_candidate_band_match(self):
        case = registry_fixture()
        executable = self.directory / "fake-lt"
        executable.touch()
        reference = {"values": np.array([[1.0]]), "kind": "two-step empirical", "verified": True,
                     "absolute_bound": 1.0, "normalized_bound": 1000.0}
        result = {"waveform_data": Waveform(np.array([0.0]), np.array([[1.000009]])),
                  "cold_wall_seconds": 2.0, "first_seconds": 0.2, "warm_seconds": 0.01,
                  "method": "test", "effectivecontrols": {}, "requested_controls": {}}
        with patch("compare.build_reference", return_value=reference), \
                patch("compare.solve", return_value=result), \
                patch("compare.lt_observations", return_value=({}, np.array([[[1.00001]]]))):
            rows, _ = compare.comparison(Path("fake"), executable, case, "dc",
                                         self.directory, self.directory, 1, 1, (0.5, 2))
        self.assertEqual({row["status"] for row in rows}, {"unverified_reference"})
        self.assertTrue(all("lt_logged_over_julia_warm" not in row for row in rows))

    def test_analytic_reference_is_used_without_solve_but_keeps_roundoff_allowance(self):
        case = registry_fixture()
        case["analytic_waveforms"] = {"dc": "analytic.csv"}
        (self.directory / "analytic.csv").write_text("grid,a\n0,1\n")
        with patch("compare.solve") as solve:
            reference = compare.build_reference(Path("fake"), case, "dc", self.directory, 1,
                                                1e-9, 1e-6, self.directory)
        solve.assert_not_called()
        self.assertTrue(reference["kind"].startswith("analytic"))
        self.assertGreater(reference["absolute_bound"], 0)
        self.assertGreater(reference["normalized_bound"], 0)

    def test_unused_direct_controls_cannot_fake_reference_convergence(self):
        case = registry_fixture()
        result = {"waveform_data": Waveform(np.array([0.0]), np.array([[1.0]])),
                  "unused_controls": ["reltol", "atol"]}
        with patch("compare.solve", return_value=result) as solve:
            reference = compare.build_reference(Path("fake"), case, "dc", self.directory, 1,
                                                1e-9, 1e-6, self.directory)
        solve.assert_called_once()
        self.assertFalse(reference["verified"])
        self.assertTrue(math.isnan(reference["absolute_bound"]))
        self.assertIn("no independent/refined reference", reference["kind"])

    def test_roundoff_allowance_uses_signal_scale_even_for_a_zero_probe(self):
        case = registry_fixture()
        case["sources"] = {"v1": {"dc": 0.1, "offset": 0.1, "amplitude": 0.2, "ac_peak": 0.2}}
        case["analytic_waveforms"] = {"dc": "analytic.csv"}
        (self.directory / "analytic.csv").write_text("grid,a\n0,0\n")
        reference = compare.build_reference(Path("fake"), case, "dc", self.directory, 1,
                                            1e-9, 1e-6, self.directory)
        self.assertGreater(reference["absolute_bound"], 1e-16)

    def independent_fixture(self, difference=1e-10):
        case = registry_fixture()
        case["tolerances"] = {"td": 2e-5}
        case["independent_waveforms"] = {"td": {
            "waveform": "rk4_coarse.csv", "finer_waveform": "rk4_fine.csv",
            "method": "independent_scalar_rk4", "coarse_maxstep": 1e-7, "fine_maxstep": 5e-8}}
        (self.directory / "rk4_coarse.csv").write_text(
            f"time_s,a\n0,0\n0.0005,{1 + difference:.17g}\n0.001,2\n")
        (self.directory / "rk4_fine.csv").write_text("time_s,a\n0,0\n0.0005,1\n0.001,2\n")
        return case

    def test_independent_rk4_reference_recomputes_coarse_fine_error_and_uses_fine_values(self):
        case = self.independent_fixture()
        with patch("compare.solve") as solve:
            reference = compare.build_reference(Path("fake"), case, "td", self.directory, 1,
                                                1e-9, 1e-6, self.directory)
        solve.assert_not_called()
        self.assertTrue(reference["verified"])
        self.assertIn("independent numerical", reference["kind"])
        self.assertNotIn("analytic", reference["kind"])
        self.assertGreater(reference["absolute_bound"], 0)
        np.testing.assert_array_equal(reference["values"], [[0, 1, 2]])
        delta = error_metrics(np.array([[0, 1 + 1e-10, 2]]), reference["values"], 1e-9, 1e-6)
        self.assertGreater(reference["normalized_bound"], 4 * delta["normalized_error"])
        coarse = np.array([[0, 1 + 1e-10, 2]])
        roundoff = 16 * np.finfo(float).eps * 2
        expected = np.max((4 * np.abs(reference["values"] - coarse) + roundoff)
                          / (1e-9 + 1e-6 * np.abs(reference["values"])))
        self.assertAlmostEqual(reference["normalized_bound"], expected)

    def test_independent_reference_uses_normalized_gate_not_looser_physical_goal(self):
        case = self.independent_fixture(difference=1e-8)
        reference = compare.build_reference(Path("fake"), case, "td", self.directory, 1,
                                            1e-9, 1e-6, self.directory)
        self.assertLess(reference["absolute_bound"], case["tolerances"]["td"] * 0.01)
        self.assertGreater(reference["normalized_bound"], 0.01)
        self.assertFalse(reference["verified"])

    def test_invalid_independent_reference_never_falls_back_to_analytic_or_mna(self):
        case = self.independent_fixture()
        case["analytic_waveforms"] = {"td": "rk4_fine.csv"}
        original = dict(case["independent_waveforms"]["td"])
        invalid = [{**original, "method": "analytic"}, {**original, "fine_maxstep": math.nan},
                   {**original, "settings": "invalid"},
                   {**original, "fine_maxstep": original["coarse_maxstep"]},
                   {**original, "finer_waveform": "rk4_coarse.csv"},
                   {**original, "waveform": "../outside.csv"},
                   {**original, "waveform": str(self.directory / "rk4_coarse.csv")},
                   {key: value for key, value in original.items() if key != "finer_waveform"}]
        with patch("compare.solve") as solve:
            for spec in invalid:
                case["independent_waveforms"]["td"] = spec
                with self.assertRaises(InvalidOutput):
                    compare.build_reference(Path("fake"), case, "td", self.directory, 1,
                                            1e-9, 1e-6, self.directory)
        solve.assert_not_called()

    def test_independent_catalog_reference_rejects_stale_files(self):
        case = self.independent_fixture()
        case["_catalog_started_ns"] = max((self.directory / name).stat().st_mtime_ns
                                           for name in ("rk4_coarse.csv", "rk4_fine.csv")) + 1
        with self.assertRaisesRegex(InvalidOutput, "stale"):
            compare.build_reference(Path("fake"), case, "td", self.directory, 1,
                                    1e-9, 1e-6, self.directory)

    def test_fresh_independent_catalog_files_are_accepted_without_reference_launches(self):
        def exported(command, output, timeout):
            (output / "catalog.toml").write_text(
                'protocol_version=1\n[[cases]]\nname="cap"\ncir="V1 a 0 DC 1\\n"\n'
                'probes=["a"]\nanalyses=["td"]\ntime_s=[0,0.0005,0.001]\n'
                '[cases.independent_waveforms.td]\nmethod="independent_scalar_rk4"\n'
                'waveform="coarse.csv"\nfiner_waveform="fine.csv"\n'
                'coarse_maxstep=1e-7\nfine_maxstep=5e-8\n')
            (output / "coarse.csv").write_text("time_s,a\n0,0\n0.0005,1.0000000001\n0.001,2\n")
            (output / "fine.csv").write_text("time_s,a\n0,0\n0.0005,1\n0.001,2\n")
            return 0.2
        with patch("compare.command_run", side_effect=exported):
            cases, output = compare.load_catalog(Path("fake"), self.directory, 1)
        with patch("compare.solve") as solve:
            reference = compare.build_reference(Path("fake"), cases[0], "td", self.directory, 1,
                                                1e-9, 1e-6, output)
        solve.assert_not_called()
        self.assertTrue(reference["verified"])

    def test_report_has_compact_summary_headings_and_preserves_detailed_csv(self):
        rows = [{"case": "cap", "analysis": "td", "lt_profile": "tight", "status": "no_match",
                 "lt_absolute_error": 1e-8, "julia_absolute_error": 2e-8,
                 "lt_normalized_error": 0.03, "reference_kind": "independent numerical RK4",
                 "detail": "measured, no matching candidate"}]
        docs = self.directory / "generated.md"
        compare.write_reports(self.directory, rows, [], ["python", "compare.py"], {}, docs)
        markdown = docs.read_text()
        header = next(line for line in markdown.splitlines() if line.startswith("| Case |"))
        self.assertEqual(len(header.split("|")) - 2, 10)
        self.assertIn("## Independent references", markdown)
        self.assertIn("## Julia timing and numerical controls", markdown)
        document = (self.directory / "report.html").read_text()
        self.assertIn("<h2>Summary</h2>", document)
        paragraphs = [part.split("</p>", 1)[0] for part in document.split("<p>")[1:]]
        self.assertLess(max(len(paragraph.split()) for paragraph in paragraphs), 250)
        with (self.directory / "report.csv").open(newline="") as file:
            reader = csv.DictReader(file)
            row = next(reader)
        self.assertIn("lt_normalized_error", row)
        self.assertIn("reference_uncertainty_normalized", row)
        self.assertEqual(row["detail"], rows[0]["detail"])

    def test_independent_result_reference_avoids_second_reference_process_and_rejects_stale_file(self):
        case = registry_fixture()
        def exported(command, directory, timeout):
            with (directory / "request.toml").open("rb") as file:
                request = tomllib.load(file)
            (directory / "waveform.csv").write_text("grid,a\n0,1.00001\n")
            (directory / "reference.csv").write_text("grid,a\n0,1\n")
            (directory / "result.toml").write_text(
                'status="ok"\nwarm_seconds=0.01\nfirst_seconds=0.2\nsamples_seconds=[0.01]\n'
                'method="direct"\nwaveform="waveform.csv"\n'
                '[effectivecontrols]\n' + f'reltol={request["reltol"]!r}\natol={request["atol"]!r}\n'
                '[reference]\nkind="analytic"\nwaveform="reference.csv"\nindependent=true\n'
                'max_absolute_error=0.00001\n')
            return 1.0
        with patch("compare.command_run", side_effect=exported) as command:
            reference = compare.build_reference(Path("fake"), case, "dc", self.directory, 1,
                                                1e-9, 1e-6, self.directory)
        command.assert_called_once()
        self.assertTrue(reference["kind"].startswith("analytic independent"))
        self.assertEqual(reference["values"][0, 0], 1)
        self.assertEqual(reference["refinement_pairs"], 0)
        def missing_reference(command, directory, timeout):
            self.assertFalse((directory / "reference.csv").exists())
            result = exported(command, directory, timeout)
            (directory / "reference.csv").unlink()
            return result
        (self.directory / "reference.csv").write_text("grid,a\n0,999\n")
        with patch("compare.command_run", side_effect=missing_reference):
            with self.assertRaisesRegex(InvalidOutput, "fresh reference.csv"):
                compare.solve(Path("fake"), case, "dc", self.directory, 1, 1,
                              {"reltol": 1e-9, "atol": 1e-11}, "candidate")
        self.assertFalse((self.directory / "reference.csv").exists())

    def test_catalog_requires_fresh_output(self):
        output = self.directory / "catalog"
        output.mkdir()
        (output / "catalog.toml").write_text('[[cases]]\nname="stale"\n')
        with patch("compare.command_run", return_value=1):
            with self.assertRaisesRegex(InvalidOutput, "fresh catalog.toml"):
                compare.load_catalog(Path("fake"), self.directory, 1)
        self.assertFalse((output / "catalog.toml").exists())

    def test_catalog_rejects_unknown_protocol_version(self):
        def future(command, directory, timeout):
            (directory / "catalog.toml").write_text('protocol_version=2\n[[cases]]\nname="future"\n')
            return 1.0
        with patch("compare.command_run", side_effect=future):
            with self.assertRaisesRegex(InvalidOutput, "protocol_version"):
                compare.load_catalog(Path("fake"), self.directory, 1)

    def test_catalog_cleanup_is_named_and_confined(self):
        output = self.directory / "catalog"
        output.mkdir()
        for name in ("old.cir", "old.csv", "old_coarse.csv", "old_fine.csv", "unrelated.csv"):
            (output / name).write_text("preserve unless named")
        outside = self.directory / "outside.csv"
        outside.write_text("never delete")
        (output / "catalog.toml").write_text(
            '[[cases]]\nname="old"\ncir="old.cir"\n'
            '[cases.analytic_waveforms]\ntd="old.csv"\nac="../outside.csv"\n'
            '[cases.independent_waveforms.td]\nwaveform="old_coarse.csv"\nfiner_waveform="old_fine.csv"\n')
        with patch("compare.command_run", return_value=1):
            with self.assertRaises(InvalidOutput):
                compare.load_catalog(Path("fake"), self.directory, 1)
        self.assertFalse((output / "old.cir").exists())
        self.assertFalse((output / "old.csv").exists())
        self.assertFalse((output / "old_coarse.csv").exists())
        self.assertFalse((output / "old_fine.csv").exists())
        self.assertTrue((output / "unrelated.csv").exists())
        self.assertTrue(outside.exists())

    def test_one_command_defaults_to_five_small_cases_and_records_unknown_name(self):
        cases = [{"name": f"small_{index}", "analyses": ["dc"], "default": True} for index in range(6)]
        cases.append({"name": "mesh_10000", "analyses": ["td"], "large": True})
        def result(*args):
            return [{"case": args[2]["name"], "status": "julia_only_missing_lt"}], []
        with patch("compare.load_catalog", return_value=(cases, self.directory)), \
                patch("compare.comparison", side_effect=result) as compare_case, \
                patch("compare.environment_metadata", return_value={}), \
                patch("compare.write_reports") as writer, \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(compare.main(["--julia", "fake", "--repetitions", "1"]), 0)
            self.assertEqual(compare_case.call_count, 5)
            self.assertEqual(len(writer.call_args.args[1]), 5)
            self.assertEqual(compare.main(["--julia", "fake", "--cases", "unknown"]), 0)
            self.assertEqual(writer.call_args.args[1][0]["status"], "unsupported_case")
            self.assertEqual(compare_case.call_count, 5)
            self.assertIsNotNone(writer.call_args.args[-1])

    def test_default_selection_never_launches_large_case_even_if_catalog_order_changes(self):
        cases = [{"name": "mesh_10000", "analyses": ["td"], "estimated_unknowns": 10000, "default": True}]
        cases += [{"name": f"small_{index}", "analyses": ["dc"], "estimated_unknowns": 3} for index in range(5)]
        def result(*args):
            self.assertTrue(args[2]["name"].startswith("small_"))
            return [{"case": args[2]["name"], "status": "no_match"}], []
        with patch("compare.load_catalog", return_value=(cases, self.directory)), \
                patch("compare.comparison", side_effect=result) as compare_case, \
                patch("compare.environment_metadata", return_value={}), \
                patch("compare.write_reports"), \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(compare.main(["--julia", "fake"]), 0)
        self.assertEqual(compare_case.call_count, 5)

    def test_analysis_selector_runs_only_requested_capability(self):
        cases = [{"name": "small", "analyses": ["dc", "ac", "td"], "default": True}]
        def result(*args):
            return [{"case": args[2]["name"], "analysis": args[3], "status": "no_match"}], []
        with patch("compare.load_catalog", return_value=(cases, self.directory)), \
                patch("compare.comparison", side_effect=result) as compare_case, \
                patch("compare.environment_metadata", return_value={}), \
                patch("compare.write_reports") as writer, \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(compare.main(["--julia", "fake", "--analyses", "td"]), 0)
            self.assertEqual(compare_case.call_count, 1)
            self.assertEqual(compare_case.call_args.args[3], "td")
            self.assertEqual(compare.main(["--julia", "fake", "--analyses", "hb"]), 0)
            self.assertEqual(compare_case.call_count, 1)
            self.assertEqual(writer.call_args.args[1][0]["status"], "unsupported_case")

    def test_single_candidate_smoke_uses_baseline_without_mutating_registry(self):
        case = registry_fixture()
        case["default"] = True
        case["candidate_strategy"] = {"td": "maxstep"}
        def result(*args):
            controls = compare.candidate_controls(args[2], args[3])
            self.assertEqual(len(controls), 1)
            self.assertEqual(controls[0]["maxstep"], case["controls"]["maxstep"])
            return [{"case": case["name"], "status": "no_match"}], []
        with patch("compare.load_catalog", return_value=([case], self.directory)), \
                patch("compare.comparison", side_effect=result) as compare_case, \
                patch("compare.environment_metadata", return_value={}), \
                patch("compare.write_reports"), \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(compare.main(["--julia", "fake", "--analyses", "td", "--single-candidate"]), 0)
        self.assertEqual(compare_case.call_count, 1)
        self.assertEqual(case["candidate_strategy"]["td"], "maxstep")

    def test_single_candidate_disables_lte_sweep_without_relabeling_it_as_newton(self):
        case = registry_fixture()
        case["default"] = True
        case["candidate_strategy"] = {"td": "lte"}
        case["controls"]["adaptive_supported"] = True
        def result(*args):
            selected = args[2]
            self.assertEqual(compare.strategy(selected, "td"), "lte")
            controls = compare.candidate_controls(selected, "td")
            self.assertEqual(controls, [{"maxstep": case["controls"]["maxstep"],
                                         "reltol": case["controls"]["reltol"], "atol": case["controls"]["atol"]}])
            return [{"case": case["name"], "status": "no_match"}], []
        with patch("compare.load_catalog", return_value=([case], self.directory)), \
                patch("compare.comparison", side_effect=result), \
                patch("compare.environment_metadata", return_value={}), \
                patch("compare.write_reports"), \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(compare.main(["--julia", "fake", "--analyses", "td", "--single-candidate"]), 0)
        self.assertNotIn("_single_candidate", case)
        self.assertEqual(case["candidate_strategy"]["td"], "lte")

    def test_cli_allow_large_cannot_be_enabled_by_catalog_and_survives_single_candidate_override(self):
        case = registry_fixture()
        case.update(name="rc_ladder_1000", large=True, estimated_unknowns=1000, allow_large=True)
        observed = []
        def result(*args):
            selected = args[2]
            observed.append(selected["allow_large"])
            for profile in ("reference", "candidate"):
                request = compare.prepare_request(selected, "td", self.directory / profile, 1,
                                                  selected["controls"], profile)
                self.assertEqual(request["allow_large"], selected["allow_large"])
            status = "no_match" if selected["allow_large"] else "cost_guard"
            return [{"case": selected["name"], "status": status}], []
        options = ["--julia", "fake", "--cases", case["name"], "--analyses", "td", "--single-candidate"]
        with patch("compare.load_catalog", return_value=([case], self.directory)), \
                patch("compare.comparison", side_effect=result), \
                patch("compare.environment_metadata", return_value={}), \
                patch("compare.write_reports"), \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(compare.main(options), 0)
            self.assertEqual(compare.main([*options, "--allow-large"]), 0)
        self.assertEqual(observed, [False, True])
        self.assertIs(case["allow_large"], True)

    def test_cli_nonfinite_timeout_or_invalid_repetitions_are_rejected(self):
        for options in (["--timeout", "nan"], ["--timeout", "inf"], ["--repetitions", "0"],
                        ["--match-band", "2", "3"], ["--match-band", "nan", "2"]):
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as caught:
                compare.main(["--julia", "fake", *options])
            self.assertEqual(caught.exception.code, 2)


if __name__ == "__main__":
    unittest.main()

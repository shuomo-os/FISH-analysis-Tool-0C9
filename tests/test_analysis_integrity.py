"""Data and orchestration regression tests; no GUI or external tool required."""
import ast
import csv
import math
import os
import queue
import tempfile
import threading
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import pandas as pd

# Load only the selected definitions, without executing application startup.
source = ast.parse((Path(__file__).resolve().parents[1] / "0C9.py").read_text(encoding="utf-8"))
names = {"read_analysis_input", "read_analysis_output", "summarize_analysis_output", "DNAProbeAnalyzerUI"}
scope = dict(pd=pd, csv=csv, os=os, math=math)
tree = ast.Module(body=[node for node in source.body if getattr(node, "name", None) in names], type_ignores=[])
exec(compile(tree, "0C9.py", "exec"), scope)
read_input = scope["read_analysis_input"]
read_output = scope["read_analysis_output"]
summarize = scope["summarize_analysis_output"]
UI = scope["DNAProbeAnalyzerUI"]


class AnalysisTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)

    def write(self, name, value):
        path = self.directory / name
        path.write_bytes(value.encode("utf-8"))
        return path

    def test_input_csv_and_tsv_with_quoted_fields(self):
        a = self.write("a.csv", '\ufeffid,sequence\n"a,b",item\n')
        b = self.write("b.tsv", '\ufeffid\tsequence\n"a,b"\titem\n')
        assert read_input(a).equals(read_input(b))
        self.assertEqual(read_input(a).iloc[0].id, "a,b")

    def test_bad_input_fails_explicitly(self):
        for value in ("id,value\na,b\n", "sequence\n", "id,sequence\na,b,c\n",
                      "id,sequence\na\n", "sequence,sequence\na,b\n"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                read_input(self.write("bad.csv", value))

    def test_numeric_reference_and_tsv_readback(self):
        result = self.write("out.tsv", "id\tsequence\tvalid_sequence\ttm\tgc_content\n"
                          "a\tlabel\tTrue\t20\t10\nb\tlabel\tTrue\t40\t30\n"
                          "c\tlabel\tFalse\t999\t999\n")
        self.assertEqual(summarize(read_output(result), 3), ["3", "2", "30.00°C", "20.00%"])

    def test_missing_is_not_zero(self):
        result = self.write("out.csv", "id,sequence,valid_sequence,tm,gc_content\na,label,False,,\n")
        self.assertEqual(summarize(read_output(result), 1), ["1", "0", "—", "—"])

    def test_bad_results_are_not_success(self):
        for flag, value, count in (("maybe", "20", 1), ("True", "inf", 1), ("True", "not-a-number", 1),
                                   ("True", "20", 2)):
            with self.subTest(flag=flag, value=value, count=count), self.assertRaises(ValueError):
                path = self.write("out.csv", f"id,sequence,valid_sequence,tm,gc_content\na,label,{flag},{value},10\n")
                summarize(read_output(path), count)

    def run_job(self, external_result=None, cancel=False, invalid=False):
        self.write("in.tsv", "id\tsequence\na\tlabel\n")
        self.write("out.csv", "id,sequence,valid_sequence,tm,gc_content\na,label,True,20,10\n" if not invalid else "bad\n")
        ui = object.__new__(UI)
        for name, value in dict(input_file=self.directory / "in.tsv", output_file=self.directory / "out.csv",
                                tm_method="unchanged", run_blast=external_result is not None,
                                blast_path="", db_path="", blast_output="").items():
            setattr(ui, f"{name}_var", SimpleNamespace(get=lambda value=value: value))
        ui.ui_update_queue = queue.Queue()
        ui.pause_flag, ui.cancel_flag = threading.Event(), threading.Event()
        ui.update_status, ui.update_progress, ui.log_message = Mock(), Mock(), Mock()
        def analyze(**kwargs):
            self.assertEqual(len(kwargs["input_frame"]), kwargs["total_rows"])
            if cancel:
                ui.cancel_flag.set()
            return True
        ui.analyzer = SimpleNamespace(analyze_probes=analyze)
        def external(config):
            self.assertNotIn("分析完成", [call.args[0] for call in ui.update_status.call_args_list])
            return external_result
        ui.run_blast_analysis = Mock(side_effect=external)
        ui.run_analysis()
        return ui, [args[0] for task, args in ui.ui_update_queue.queue if task == "notice"]

    def test_optional_step_sets_final_status(self):
        for success in (True, False):
            with self.subTest(success=success):
                ui, notices = self.run_job(external_result=success)
                self.assertEqual(notices, ["showinfo" if success else "showwarning"])
                ui.run_blast_analysis.assert_called_once()
                if success:
                    ui.update_status.assert_called_with("分析完成")
                else:
                    ui.update_status.assert_called_with("基础结果已保存，外部步骤未完成")

    def test_invalid_output_stops_optional_step(self):
        ui, notices = self.run_job(external_result=True, invalid=True)
        self.assertEqual(notices, ["showerror"])
        ui.run_blast_analysis.assert_not_called()

    def test_cancelled_does_not_report_completion(self):
        ui, notices = self.run_job(external_result=True, cancel=True)
        self.assertEqual(notices, ["showinfo"])
        ui.run_blast_analysis.assert_not_called()
        ui.update_status.assert_called_with("分析已取消")

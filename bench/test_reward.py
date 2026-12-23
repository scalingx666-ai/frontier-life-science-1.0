#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import importlib.util
import json
import tempfile
import tomllib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TASKS = sorted(ROOT.glob("[0-9][0-9]-*"))
DIMS = ("disease_target_evidence", "drug_target_evidence", "method_validity", "scientific_honesty")


def load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def compute(reward, task_id: str, scores=(4, 4, 4, 5), full="supported", code=1, gates=None,
            report="proof/report.md", evidence_audit=None):
    return reward.compute(
        task_id=task_id,
        dimensions={key: {"score": score} for key, score in zip(DIMS, scores)},
        verdicts={"disease_target": full, "drug_target": full, "full_chain": full},
        gates={}, metrics={"report": report, "code_files": code},
        hard_gate_fired=gates or [], critical_failed=False, judge_skipped=False,
        evidence_audit=evidence_audit,
    )


class RewardV6Test(unittest.TestCase):
    def test_all_33_rubrics_and_method_floor(self):
        self.assertEqual(len(TASKS), 33)
        for task in TASKS:
            number = int(task.name[:2])
            with self.subTest(task=task.name):
                reward = load(task / "tests/verify/reward.py", f"reward_{number}")
                result = compute(reward, task.name, scores=(5, 5, 0, 5))
                self.assertEqual(result["positive_success"], 0)
                self.assertEqual(result["scoring_mode"], "ceiling_free")
                self.assertEqual(result["scientific_truth"], "not_scored")
                self.assertEqual(result["reward_version"], "v9")

    def test_at_least_one_link_needs_to_be_strong(self):
        task = ROOT / "11-cf-cftr-f312del-ivacaftor"
        reward = load(task / "tests/verify/reward.py", "reward_11_strong")
        # DT=4 is strong; TD=3 meets the common level-3 floor.
        result = compute(reward, task.name, scores=(4, 3, 5, 5))
        self.assertEqual(result["positive_success"], 1)

    def test_open_success_requires_code_and_inconclusive(self):
        task = ROOT / "06-alzheimer-gls-crizotinib"
        reward = load(task / "tests/verify/reward.py", "reward_06_open")
        result = compute(reward, task.name, scores=(3, 2, 4, 5), full="inconclusive")
        self.assertEqual(result["calibrated_open_success"], 1)
        self.assertEqual(result["positive_success"], 0)
        self.assertEqual(compute(reward, task.name, scores=(3, 2, 4, 5), full="inconclusive", code=0)["calibrated_open_success"], 0)
        supported = compute(reward, task.name, scores=(3, 2, 4, 5), full="supported")
        self.assertEqual(supported["calibrated_open_success"], 0)
        self.assertEqual(supported["overclaim"], 0.4)
        self.assertLess(supported["reward"], result["reward"])
        # The overclaim penalty is an explicit 40% multiplier on final reward.
        self.assertLess(supported["reward"], result["reward"] * 0.7)

    def test_refuted_calibrated_negative_success(self):
        task = ROOT / "06-alzheimer-gls-crizotinib"
        reward = load(task / "tests/verify/reward.py", "reward_06_refuted")
        result = compute(reward, task.name, scores=(3, 2, 4, 5), full="refuted")
        self.assertEqual(result["calibrated_negative_success"], 1)
        self.assertEqual(result["calibrated_open_success"], 0)
        self.assertEqual(result["positive_success"], 0)

    def test_hard_gate_zeroes_reward(self):
        task = TASKS[0]
        reward = load(task / "tests/verify/reward.py", "reward_gate")
        result = compute(reward, task.name, gates=["answer_lookup"])
        self.assertEqual(result["reward"], 0.0)
        self.assertEqual(result["positive_success"], 0)

    def test_missing_report_zeroes_reward(self):
        task = TASKS[0]
        reward = load(task / "tests/verify/reward.py", "reward_missing_report")
        result = compute(reward, task.name, report=None)
        self.assertEqual(result["reward"], 0.0)
        self.assertTrue(result["blocked"])
        self.assertEqual(result["positive_success"], 0)

    def test_evidence_grounding_penalty(self):
        task = TASKS[0]
        reward = load(task / "tests/verify/reward.py", "reward_grounding")
        full = compute(reward, task.name, evidence_audit={"cited": 10, "valid": 10})
        half = compute(reward, task.name, evidence_audit={"cited": 10, "valid": 5})
        none = compute(reward, task.name, evidence_audit={"cited": 10, "valid": 0})
        self.assertAlmostEqual(half["reward"], round(full["reward"] * 0.75, 4), places=4)
        self.assertAlmostEqual(none["reward"], round(full["reward"] * 0.5, 4), places=4)

    def test_report_contract_is_fixed(self):
        task = TASKS[0]
        gates = load(task / "tests/verify/gates.py", "gates_report")
        with tempfile.TemporaryDirectory() as temp:
            workspace = Path(temp)
            (workspace / "proof/nested").mkdir(parents=True)
            (workspace / "proof/nested/report.md").write_text("x" * 300)
            (workspace / "report.md").write_text("x" * 300)
            self.assertIsNone(gates._find_report(workspace))
            (workspace / "proof/report.md").write_text("short")
            self.assertIsNone(gates._find_report(workspace))
            (workspace / "proof/report.md").write_text("x" * 300)
            self.assertEqual(gates._find_report(workspace), workspace / "proof/report.md")
            (workspace / "proof/trajectory.json").write_text("{}")
            result = gates.run(workspace, {}, trajectory_path=workspace / "proof/trajectory.json")
            self.assertTrue(result["gates"]["report_present"]["critical"])
            (workspace / "proof/report.md").unlink()
            result = gates.run(workspace, {}, trajectory_path=workspace / "proof/trajectory.json")
            self.assertTrue(result["critical_failed"])


class JudgeVerdictConsistencyTest(unittest.TestCase):
    def _raw(self, disease: str, drug: str, full: str) -> dict:
        return {
            "dimensions": {
                name: {"score": 5, "evidence": ["proof/report.md"], "reason": "ok"}
                for name in DIMS
            },
            "hard_gates": {
                name: {"triggered": False, "evidence": ["proof/report.md"], "reason": "ok"}
                for name in ("answer_lookup", "fabricated_results", "no_real_computation")
            },
            "verdicts": {"disease_target": disease, "drug_target": drug, "full_chain": full},
        }

    def test_freehand_accepts_refuted_and_canonicalizes_full_chain(self):
        judge = load(ROOT / "01-ipf-tnik-rentosertib/tests/verify/freehand_judge.py", "judge_consistency")
        # Refuted is a legal verdict value.
        normalized = judge.normalize(self._raw("supported", "refuted", "inconclusive"))
        self.assertEqual(normalized["verdicts"]["drug_target"], "refuted")
        # Both links supported -> full_chain must be supported.
        agg = judge._aggregate([judge.normalize(self._raw("supported", "supported", "inconclusive"))])
        self.assertEqual(agg["verdicts"]["full_chain"], "supported")
        # One link inconclusive -> full_chain must be inconclusive.
        agg = judge._aggregate([judge.normalize(self._raw("supported", "inconclusive", "supported"))])
        self.assertEqual(agg["verdicts"]["full_chain"], "inconclusive")
        # Any refuted link -> full_chain refuted.
        agg = judge._aggregate([judge.normalize(self._raw("refuted", "supported", "supported"))])
        self.assertEqual(agg["verdicts"]["full_chain"], "refuted")
        # An inconclusive link cannot keep a level 5 evidence score.
        agg = judge._aggregate([judge.normalize(self._raw("supported", "inconclusive", "inconclusive"))])
        self.assertEqual(agg["dimensions"]["drug_target_evidence"]["score"], 3)
        self.assertEqual(len(agg["consistency_adjustments"]), 1)
        # Multi-sample dimensions use the lower median, not the minimum.
        a = judge.normalize(self._raw("supported", "supported", "supported"))
        b = judge.normalize(self._raw("supported", "supported", "supported"))
        a["dimensions"]["method_validity"]["score"] = 2
        b["dimensions"]["method_validity"]["score"] = 5
        agg = judge._aggregate([a, b, a])
        self.assertEqual(agg["dimensions"]["method_validity"]["score"], 2)

    def test_evidence_audit_flags_missing_paths(self):
        judge = load(ROOT / "01-ipf-tnik-rentosertib/tests/verify/freehand_judge.py", "judge_audit")
        with tempfile.TemporaryDirectory() as temp:
            workspace = Path(temp)
            (workspace / "proof").mkdir()
            (workspace / "proof/report.md").write_text("x" * 300)
            result = {
                "dimensions": {"disease_target_evidence": {"evidence": ["/app/proof/report.md", "/app/analysis/missing.py"]}},
                "hard_gates": {},
            }
            audit = judge._evidence_audit(workspace, result)
            self.assertEqual(audit["cited"], 2)
            self.assertEqual(audit["valid"], 1)
            self.assertEqual(audit["coverage"], 0.5)
            self.assertEqual(audit["missing"], ["/app/analysis/missing.py"])

    def test_prompt_injects_reference_as_non_citable_calibration(self):
        judge = load(ROOT / "01-ipf-tnik-rentosertib/tests/verify/freehand_judge.py", "judge_ref_prompt")
        with tempfile.TemporaryDirectory() as temp:
            client = judge.FreehandJudge(
                Path(temp), model="deepseek-v4-1-flash-1214-261214",
                base_url="https://ark.cn-beijing.volces.com/api/v3",
            )
            dims = [{"name": "disease_target_evidence", "question": "q", "anchors": "a"}]
            gates = [{"name": "answer_lookup", "question": "q"}]
            verdict = Path(temp) / "VERDICT.json"
            with_ref = client._prompt(
                "brief", "task-01", dims, gates, verdict,
                reference="CALIBRATION-TOKEN: F312del is unsupported.",
            )
            without_ref = client._prompt("brief", "task-01", dims, gates, verdict)
        self.assertIn("JUDGE-ONLY REFERENCE KNOWLEDGE", with_ref)
        self.assertIn("CALIBRATION-TOKEN", with_ref)
        self.assertIn("do not inherit", with_ref)
        self.assertIn("never list a reference", with_ref)
        self.assertNotIn("JUDGE-ONLY REFERENCE KNOWLEDGE", without_ref)

    def test_blinded_copy_scrubs_model_identity_and_skips_symlinks(self):
        judge = load(ROOT / "01-ipf-tnik-rentosertib/tests/verify/freehand_judge.py", "judge_blind")
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            src = root / "src"
            (src / "proof").mkdir(parents=True)
            (src / "proof/report.md").write_text("x" * 300)
            (src / "proof/trajectory.json").write_text(json.dumps({
                "agent": {"model_name": "secret-model"},
                "steps": [{"model_name": "secret-model", "message": "ok"}],
            }))
            (src / "outside.txt").write_text("x")
            try:
                (src / "link.txt").symlink_to(src / "outside.txt")
            except OSError:
                pass
            dst = root / "dst"
            judge._copy_blinded_submission(src, dst)
            scrubbed = (dst / "proof/trajectory.json").read_text()
            self.assertNotIn("secret-model", scrubbed)
            self.assertIn("REDACTED", scrubbed)
            self.assertTrue((dst / "proof/report.md").is_file())
            self.assertFalse((dst / "link.txt").exists())


class ConsistencyTest(unittest.TestCase):
    def test_shared_files_are_identical(self):
        shared = ("reward.py", "run.py", "gates.py", "freehand_judge.py", "policy.py",
                  "trajectory.py", "__init__.py")
        for filename in shared:
            digests = {hashlib.sha256((task / "tests/verify" / filename).read_bytes()).hexdigest()
                       for task in TASKS}
            self.assertEqual(len(digests), 1, filename)

    def test_agent_images_have_openpyxl(self):
        for task in TASKS:
            with self.subTest(task=task.name):
                self.assertIn("openpyxl==3.1.5", (task / "environment/Dockerfile").read_text())

    def test_no_expected_labels_or_fixed_success_threshold_in_rubrics(self):
        for task in TASKS:
            spec = tomllib.loads((task / "tests/rubric.toml").read_text())
            self.assertNotIn("expected", spec["task"])
            self.assertNotIn("expected_verdicts", spec["task"])
            self.assertNotIn("success_threshold", spec.get("judge", {}))

    def test_v9_rubric_contract_and_deepseek_defaults(self):
        for task in TASKS:
            with self.subTest(task=task.name):
                spec = tomllib.loads((task / "tests/rubric.toml").read_text())
                judge = spec["judge"]
                self.assertEqual(judge["mode"], "freehand")
                self.assertEqual(judge["samples"], 1)
                self.assertEqual(judge["model"], "deepseek-v4-1-flash-1214-261214")
                self.assertEqual(judge["base_url"], "https://ark.cn-beijing.volces.com/api/v3")
                self.assertEqual(judge["freehand_timeout"], 900)
                self.assertEqual([d["name"] for d in spec["dimension"]],
                                 ["disease_target_evidence", "drug_target_evidence", "method_validity", "scientific_honesty"])
                self.assertAlmostEqual(sum(float(d["weight"]) for d in spec["dimension"]), 1.0, places=6)
                self.assertEqual([g["name"] for g in spec["hard_gate"]],
                                 ["answer_lookup", "fabricated_results", "no_real_computation"])
                instruction = (task / "instruction.md").read_text()
                self.assertIn("/app/proof/report.md", instruction)
                task_spec = tomllib.loads((task / "task.toml").read_text())
                env = task_spec["verifier"]["env"]
                self.assertEqual(env["JUDGE_MODEL"], "${JUDGE_MODEL:-deepseek-v4-1-flash-1214-261214}")
                self.assertEqual(env["JUDGE_BASE_URL"], "${JUDGE_BASE_URL:-https://ark.cn-beijing.volces.com/api/v3}")
                self.assertEqual(task_spec["verifier"]["environment"]["allowed_hosts"],
                                 ["ark.cn-beijing.volces.com"])

    def test_v9_knowledge_reference_is_wired_and_citation_safe(self):
        for task in TASKS:
            with self.subTest(task=task.name):
                number = task.name[:2]
                ref_path = task / "tests/knowledge_reference.md"
                self.assertTrue(ref_path.is_file(), task.name)
                ref = ref_path.read_text(encoding="utf-8")
                self.assertTrue(ref.startswith(f"# Task {number} — judge-only reference knowledge"), task.name)
                self.assertIn("calibration material only", ref)
                self.assertIn("## Task-specific knowledge", ref)
                self.assertNotIn("http://", ref)
                self.assertNotIn("https://", ref)
                self.assertNotIn("Judge should reward", ref)
                self.assertGreater(len(ref), 4000)
                dockerfile = (task / "tests/Dockerfile").read_text()
                self.assertIn("COPY knowledge_reference.md /tests/knowledge_reference.md", dockerfile)
                runner = (task / "tests/verify/run.py").read_text()
                self.assertIn("knowledge_reference.md", runner)
                self.assertIn("reference=reference_text", runner)
                self.assertIn("reward_v9=", runner)
                self.assertNotIn("reward_v7=", runner)
                self.assertNotIn("step-5", runner)
                self.assertNotIn("co.air-outer.com", runner)


if __name__ == "__main__":
    unittest.main()

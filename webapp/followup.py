from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Iterable, Mapping

from . import config
from .active_site import run_active_site_conservation_check
from .external_apis import (
    run_interpro_api_lookup,
    run_kegg_api_lookup,
    run_quickgo_api_lookup,
    run_rhea_reaction_api_check,
    run_scanprosite_api_scan,
    run_uniprot_feature_api_check,
)
from .local_tools import (
    run_diamond_rerun,
    run_folddisco_rerun,
    run_blast_rerun,
    run_foldseek_rerun,
    run_interproscan_scan,
    run_kofamscan_scan,
    run_pfam_hmm_scan,
    run_prosite_motif_scan,
    run_trembl_blast_rerun,
)
from .normalizer import build_candidates, normalize_inputs, summarize_predictions
from .review_reasons import classify_review_reasons
from .schemas import (
    DocumentEvidence,
    FollowUpAction,
    FollowUpEvidence,
    LiteratureBundle,
    ProteinPacket,
    VerificationResult,
)
from .verifier import SafeVerifier


class LocalFollowUpRunner:
    """Run lightweight local checks before escalating to expensive tools."""

    def __init__(self, manifest: Mapping[str, Any]) -> None:
        self.manifest = manifest
        self.ref_dir = Path(str(manifest.get("ref_dir") or config.REFERENCE_DIR))
        self.mapping_file = self._mapping_file()
        self.min_probabilities = manifest.get("min_probabilities") or {}
        self.job_dir = Path(str(manifest.get("job_dir") or config.JOBS_ROOT / "adhoc"))
        self.enable_local_reruns = bool(
            manifest.get("enable_local_reruns", config.ENABLE_LOCAL_TOOL_RERUNS)
        )
        self.enable_domain_scans = bool(
            manifest.get("enable_domain_scans", config.ENABLE_DOMAIN_SCANS)
        )
        self.enable_active_site_checks = bool(
            manifest.get("enable_active_site_checks", config.ENABLE_ACTIVE_SITE_CHECKS)
        )
        self.enable_external_api_evidence = bool(
            manifest.get("enable_external_api_evidence", config.ENABLE_EXTERNAL_EVIDENCE_APIS)
        )
        rerun_tools = manifest.get("rerun_tools") or []
        self.rerun_tools = {str(tool) for tool in rerun_tools} or {
            "blast",
            "trembl",
            "foldseek",
            "diamond",
            "kofamscan",
            "folddisco",
        }
        domain_scan_tools = manifest.get("domain_scan_tools") or []
        self.domain_scan_tools = {
            str(tool) for tool in domain_scan_tools
        } or {"interproscan", "pfam", "prosite"}
        try:
            configured_rounds = int(manifest.get("max_followup_rounds", config.FOLLOWUP_MAX_ROUNDS))
        except (TypeError, ValueError):
            configured_rounds = 3
        # Round 1 is the initial verifier pass; rounds 2-3 are bounded local follow-up passes.
        self.max_followup_rounds = min(3, max(2, configured_rounds))
        self._unfiltered_cache: dict[str, dict[str, dict[str, Any]]] = {}
        self._ec_dict: dict[str, list[Any]] | None = None

    def run(
        self,
        *,
        packet: ProteinPacket,
        initial_result: VerificationResult,
        verifier: SafeVerifier,
        literature_bundle: LiteratureBundle,
        document_evidence: list[DocumentEvidence],
    ) -> VerificationResult:
        if initial_result.curation_decision != "REVIEW":
            return self._attach_not_triggered(initial_result)

        actions: list[FollowUpAction] = []
        evidence: list[FollowUpEvidence] = []
        current_packet = packet
        current_result = initial_result
        round_summaries = [_round_summary(1, initial_result)]
        verifier_was_rerun = False

        for round_number in range(2, self.max_followup_rounds + 1):
            if current_result.curation_decision != "REVIEW":
                break
            round_actions, round_evidence, added_predictions = self._run_local_followup_round(
                packet=current_packet,
                result=current_result,
                prior_actions=actions,
                round_number=round_number,
            )
            actions.extend(round_actions)
            evidence.extend(round_evidence)

            useful_predictions = [prediction for prediction in added_predictions if prediction]
            if not useful_predictions:
                round_summaries.append(
                    f"Round {round_number}: no new local evidence strong enough for another verifier pass."
                )
                break

            current_packet = _augment_packet(current_packet, useful_predictions)
            current_result = verifier.verify(current_packet, literature_bundle, document_evidence)
            verifier_was_rerun = True
            round_summaries.append(_round_summary(round_number, current_result))

        final_result = current_result
        if not verifier_was_rerun:
            final_result = initial_result
            final_result.followup_triggered = True
            final_result.followup_actions = actions
            final_result.followup_evidence = evidence
            final_result.followup_summary = _followup_summary(
                actions, evidence, reran_verifier=False
            )
            final_result.followup_decision_change = "no_new_evidence"
            self._attach_followup_display_fields(
                final_result,
                initial_result,
                actions,
                evidence,
                round_summaries=round_summaries,
            )
            return final_result

        self._attach_followup_result(
            final_result=final_result,
            initial_result=initial_result,
            actions=actions,
            evidence=evidence,
            round_summaries=round_summaries,
        )
        return final_result

    def _run_local_followup_round(
        self,
        *,
        packet: ProteinPacket,
        result: VerificationResult,
        prior_actions: list[FollowUpAction],
        round_number: int,
    ) -> tuple[list[FollowUpAction], list[FollowUpEvidence], list[dict[str, Any]]]:
        actions: list[FollowUpAction] = []
        evidence: list[FollowUpEvidence] = []
        added_predictions: list[dict[str, Any]] = []
        targets = _followup_targets(result, packet)

        checks: list[tuple[FollowUpAction, list[FollowUpEvidence], list[dict[str, Any]]]] = []
        attempted = [*prior_actions, *actions]
        if "homology" in targets and not _action_attempted(attempted, "unfiltered_blast_check"):
            checks.append(self._check_unfiltered_blast(packet, result))
        if "structure" in targets and not _action_attempted(attempted, "unfiltered_foldseek_check"):
            checks.append(self._check_unfiltered_foldseek(packet, result))
        if "reaction" in targets and not _has_evidence_action(attempted, "reaction_rhea_check"):
            checks.append(self._check_reaction_rhea(packet, result))
        if "domain" in targets and not _action_attempted(attempted, "domain_signal_check"):
            checks.append(self._check_domain_signal(packet, result))

        for action, action_evidence, predictions in checks:
            _stamp_round(action, action_evidence, round_number)
            actions.append(action)
            evidence.extend(action_evidence)
            added_predictions.extend(predictions)

        if self.enable_external_api_evidence:
            api_actions, api_evidence, api_predictions = self._run_external_api_followup(
                packet=packet,
                result=result,
                actions=[*prior_actions, *actions],
                targets=targets,
                round_number=round_number,
            )
            actions.extend(api_actions)
            evidence.extend(api_evidence)
            added_predictions.extend(api_predictions)

        if self._should_check_active_site([*prior_actions, *actions], result, packet):
            check = run_active_site_conservation_check(
                packet=packet,
                result_final_call=result.final_call,
                mapping_file=self.mapping_file,
                output_dir=self._rerun_dir(packet.protein_id, "active_site", round_number),
            )
            _stamp_round(check.action, check.evidence, round_number)
            actions.append(check.action)
            evidence.extend(check.evidence)
            added_predictions.extend(check.predictions)

        if self._should_scan_domains([*prior_actions, *actions], result, packet):
            for scan_tool in ("interproscan", "pfam", "prosite"):
                if scan_tool not in self.domain_scan_tools:
                    continue
                action_type = {
                    "interproscan": "interproscan_scan",
                    "pfam": "pfam_hmm_scan",
                    "prosite": "prosite_motif_scan",
                }[scan_tool]
                if _action_attempted([*prior_actions, *actions], action_type):
                    continue
                if scan_tool == "interproscan":
                    scan = run_interproscan_scan(
                        packet=packet,
                        mapping_file=self.mapping_file,
                        output_dir=self._rerun_dir(packet.protein_id, "interproscan", round_number),
                    )
                elif scan_tool == "pfam":
                    scan = run_pfam_hmm_scan(
                        packet=packet,
                        mapping_file=self.mapping_file,
                        output_dir=self._rerun_dir(packet.protein_id, "pfam_hmm", round_number),
                    )
                else:
                    scan = run_prosite_motif_scan(
                        packet=packet,
                        mapping_file=self.mapping_file,
                        output_dir=self._rerun_dir(packet.protein_id, "prosite_motif", round_number),
                    )
                _stamp_round(scan.action, scan.evidence, round_number)
                actions.append(scan.action)
                evidence.extend(scan.evidence)
                added_predictions.extend(scan.predictions)

        if self._should_run_rerun_tool("blast", [*prior_actions, *actions], result, packet):
            rerun_plan = _build_rerun_plan("blast", result, packet)
            if not _rerun_profile_attempted([*prior_actions, *actions], "blast_rerun", rerun_plan):
                rerun = run_blast_rerun(
                    packet=packet,
                    mapping_file=self.mapping_file,
                    output_dir=self._rerun_dir(packet.protein_id, "blast", round_number),
                    ref_dir=self.ref_dir,
                    min_probabilities=self.min_probabilities,
                    rerun_plan=rerun_plan,
                )
                _stamp_round(rerun.action, rerun.evidence, round_number)
                actions.append(rerun.action)
                evidence.extend(rerun.evidence)
                added_predictions.extend(rerun.predictions)

        if self._should_run_rerun_tool("trembl", [*prior_actions, *actions], result, packet):
            rerun_plan = _build_rerun_plan("trembl", result, packet)
            if not _rerun_profile_attempted([*prior_actions, *actions], "trembl_blast_rerun", rerun_plan):
                rerun = run_trembl_blast_rerun(
                    packet=packet,
                    mapping_file=self.mapping_file,
                    output_dir=self._rerun_dir(packet.protein_id, "trembl_blast", round_number),
                    ref_dir=self.ref_dir,
                    min_probabilities=self.min_probabilities,
                    rerun_plan=rerun_plan,
                )
                _stamp_round(rerun.action, rerun.evidence, round_number)
                actions.append(rerun.action)
                evidence.extend(rerun.evidence)
                added_predictions.extend(rerun.predictions)

        if self._should_run_rerun_tool("diamond", [*prior_actions, *actions], result, packet):
            rerun_plan = _build_rerun_plan("diamond", result, packet)
            if not _rerun_profile_attempted([*prior_actions, *actions], "diamond_rerun", rerun_plan):
                rerun = run_diamond_rerun(
                    packet=packet,
                    mapping_file=self.mapping_file,
                    output_dir=self._rerun_dir(packet.protein_id, "diamond", round_number),
                    ref_dir=self.ref_dir,
                    min_probabilities=self.min_probabilities,
                    rerun_plan=rerun_plan,
                )
                _stamp_round(rerun.action, rerun.evidence, round_number)
                actions.append(rerun.action)
                evidence.extend(rerun.evidence)
                added_predictions.extend(rerun.predictions)

        if self._should_run_rerun_tool("kofamscan", [*prior_actions, *actions], result, packet):
            if not _action_attempted([*prior_actions, *actions], "kofamscan_scan"):
                rerun = run_kofamscan_scan(
                    packet=packet,
                    mapping_file=self.mapping_file,
                    output_dir=self._rerun_dir(packet.protein_id, "kofamscan", round_number),
                )
                _stamp_round(rerun.action, rerun.evidence, round_number)
                actions.append(rerun.action)
                evidence.extend(rerun.evidence)
                added_predictions.extend(rerun.predictions)

        if self._should_run_rerun_tool("foldseek", [*prior_actions, *actions], result, packet):
            rerun_plan = _build_rerun_plan("foldseek", result, packet)
            if not _rerun_profile_attempted([*prior_actions, *actions], "foldseek_rerun", rerun_plan):
                rerun = run_foldseek_rerun(
                    packet=packet,
                    mapping_file=self.mapping_file,
                    output_dir=self._rerun_dir(packet.protein_id, "foldseek", round_number),
                    ref_dir=self.ref_dir,
                    manifest=self.manifest,
                    min_probabilities=self.min_probabilities,
                    rerun_plan=rerun_plan,
                )
                _stamp_round(rerun.action, rerun.evidence, round_number)
                actions.append(rerun.action)
                evidence.extend(rerun.evidence)
                added_predictions.extend(rerun.predictions)

        if self._should_run_rerun_tool("folddisco", [*prior_actions, *actions], result, packet):
            if not _action_attempted([*prior_actions, *actions], "folddisco_rerun"):
                rerun = run_folddisco_rerun(
                    packet=packet,
                    mapping_file=self.mapping_file,
                    output_dir=self._rerun_dir(packet.protein_id, "folddisco", round_number),
                    manifest=self.manifest,
                )
                _stamp_round(rerun.action, rerun.evidence, round_number)
                actions.append(rerun.action)
                evidence.extend(rerun.evidence)
                added_predictions.extend(rerun.predictions)

        return actions, evidence, added_predictions

    def _run_external_api_followup(
        self,
        *,
        packet: ProteinPacket,
        result: VerificationResult,
        actions: list[FollowUpAction],
        targets: set[str],
        round_number: int,
    ) -> tuple[list[FollowUpAction], list[FollowUpEvidence], list[dict[str, Any]]]:
        api_actions: list[FollowUpAction] = []
        api_evidence: list[FollowUpEvidence] = []
        api_predictions: list[dict[str, Any]] = []

        def add(api_result) -> None:
            _stamp_round(api_result.action, api_result.evidence, round_number)
            api_actions.append(api_result.action)
            api_evidence.extend(api_result.evidence)
            api_predictions.extend(api_result.predictions)

        current_actions = [*actions, *api_actions]
        if (
            ("reaction" in targets or "domain" in targets)
            and not _action_attempted(current_actions, "uniprot_feature_api_check")
        ):
            add(
                run_uniprot_feature_api_check(
                    packet=packet,
                    result=result,
                    output_dir=self._rerun_dir(packet.protein_id, "uniprot_api", round_number),
                )
            )

        current_actions = [*actions, *api_actions]
        if "reaction" in targets:
            if not _action_attempted(current_actions, "rhea_reaction_api_check"):
                add(
                    run_rhea_reaction_api_check(
                        packet=packet,
                        result=result,
                        output_dir=self._rerun_dir(packet.protein_id, "rhea_api", round_number),
                    )
                )
            current_actions = [*actions, *api_actions]
            if not _action_attempted(current_actions, "quickgo_api_lookup"):
                add(
                    run_quickgo_api_lookup(
                        packet=packet,
                        result=result,
                        output_dir=self._rerun_dir(packet.protein_id, "quickgo_api", round_number),
                    )
                )
            current_actions = [*actions, *api_actions]
            if not _action_attempted(current_actions, "kegg_api_lookup"):
                add(
                    run_kegg_api_lookup(
                        packet=packet,
                        result=result,
                        output_dir=self._rerun_dir(packet.protein_id, "kegg_api", round_number),
                    )
                )

        current_actions = [*actions, *api_actions]
        if "domain" in targets:
            if not _action_attempted(current_actions, "interpro_api_lookup"):
                add(
                    run_interpro_api_lookup(
                        packet=packet,
                        result=result,
                        output_dir=self._rerun_dir(packet.protein_id, "interpro_api", round_number),
                    )
                )
            current_actions = [*actions, *api_actions]
            if not _action_attempted(current_actions, "scanprosite_api_scan"):
                add(
                    run_scanprosite_api_scan(
                        packet=packet,
                        result=result,
                        mapping_file=self.mapping_file,
                        output_dir=self._rerun_dir(packet.protein_id, "scanprosite_api", round_number),
                    )
                )

        return api_actions, api_evidence, api_predictions

    def _attach_not_triggered(self, result: VerificationResult) -> VerificationResult:
        result.followup_triggered = False
        result.followup_summary = (
            f"Follow-up loop was not triggered because the first-pass decision was "
            f"{result.curation_decision}."
        )
        result.followup_decision_change = "not_triggered"
        return result

    def _attach_followup_result(
        self,
        *,
        final_result: VerificationResult,
        initial_result: VerificationResult,
        actions: list[FollowUpAction],
        evidence: list[FollowUpEvidence],
        round_summaries: list[str],
    ) -> None:
        final_result.initial_final_call = initial_result.final_call
        final_result.initial_curation_decision = initial_result.curation_decision
        final_result.initial_confidence = initial_result.confidence
        final_result.initial_evidence_tier = initial_result.evidence_tier
        final_result.followup_triggered = True
        final_result.followup_actions = actions
        final_result.followup_evidence = evidence
        final_result.followup_summary = _followup_summary(actions, evidence, reran_verifier=True)
        final_result.followup_decision_change = _decision_change(initial_result, final_result)
        self._attach_followup_display_fields(
            final_result,
            initial_result,
            actions,
            evidence,
            round_summaries=round_summaries,
        )
        if final_result.followup_decision_change != "no_change":
            final_result.decision_path.append(
                f"Follow-up loop changed the first-pass decision from "
                f"{initial_result.curation_decision}/{initial_result.final_call} to "
                f"{final_result.curation_decision}/{final_result.final_call}."
            )
        else:
            final_result.decision_path.append(
                "Follow-up loop added local evidence but did not change the final curation decision."
            )

    def _check_unfiltered_blast(
        self, packet: ProteinPacket, result: VerificationResult
    ) -> tuple[FollowUpAction, list[FollowUpEvidence], list[dict[str, Any]]]:
        trigger = "First-pass result needs more curated sequence-homology support."
        if _has_supportive_tool(result, "blast"):
            return (
                FollowUpAction(
                    action_type="unfiltered_blast_check",
                    status="skipped",
                    trigger=trigger,
                    summary="Filtered BLAST already supports the selected candidate.",
                ),
                [],
                [],
            )

        path = self._unfiltered_path("blast")
        if not path:
            return (
                FollowUpAction(
                    action_type="unfiltered_blast_check",
                    status="unavailable",
                    trigger=trigger,
                    input_source="",
                    summary="No unfiltered BLAST file was available for local follow-up.",
                    next_tool_if_unresolved="Run or upload BLAST against Swiss-Prot/TrEMBL, then verify again.",
                ),
                [],
                [],
            )

        try:
            predictions = [
                _mark_followup(prediction, "unfiltered_blast_check")
                for prediction in self._unfiltered_predictions("blast", path, packet.protein_id)
                if _is_useful_blast_prediction(prediction)
            ]
        except Exception as exc:  # noqa: BLE001
            return (
                FollowUpAction(
                    action_type="unfiltered_blast_check",
                    status="failed",
                    trigger=trigger,
                    input_source=str(path),
                    summary=f"Could not inspect unfiltered BLAST results: {exc}",
                    next_tool_if_unresolved="Re-run BLAST and verify that the annotated TSV can be parsed.",
                ),
                [],
                [],
            )

        if not predictions:
            return (
                FollowUpAction(
                    action_type="unfiltered_blast_check",
                    status="skipped",
                    trigger=trigger,
                    input_source=str(path),
                    summary="Unfiltered BLAST contained no relaxed EC-bearing Swiss-Prot hit worth adding.",
                    next_tool_if_unresolved="Expand database search beyond Swiss-Prot to TrEMBL, UniPARC, or MGNify.",
                ),
                [],
                [],
            )

        evidence = [_prediction_evidence("unfiltered BLAST", prediction) for prediction in predictions[:3]]
        return (
            FollowUpAction(
                action_type="unfiltered_blast_check",
                status="succeeded",
                trigger=trigger,
                input_source=str(path),
                evidence_added=True,
                summary=f"Added {len(predictions)} relaxed BLAST annotation signal(s).",
                next_tool_if_unresolved="If still REVIEW, expand homology search beyond Swiss-Prot.",
            ),
            evidence,
            predictions,
        )

    def _should_run_rerun_tool(
        self,
        tool: str,
        actions: list[FollowUpAction],
        result: VerificationResult,
        packet: ProteinPacket,
    ) -> bool:
        if not self.enable_local_reruns or tool not in self.rerun_tools:
            return False
        if _has_supportive_tool(result, tool):
            return False
        if result.evidence_tier in {"curated_homology", "homology_structure"}:
            return False
        if tool in {"blast", "diamond"} and not _needs_sequence_followup(result, packet):
            return False
        if tool in {"blast", "trembl", "diamond"} and not _needs_sequence_followup(result, packet):
            return False
        if tool == "foldseek" and not _needs_structure_followup(result, packet):
            return False
        if tool == "folddisco" and not (
            _needs_structure_followup(result, packet) or "domain" in _followup_targets(result, packet)
        ):
            return False
        if tool == "kofamscan" and not (
            "reaction" in _followup_targets(result, packet)
            or "domain" in _followup_targets(result, packet)
        ):
            return False
        existing_action = {
            "blast": "unfiltered_blast_check",
            "trembl": "unfiltered_blast_check",
            "diamond": "unfiltered_blast_check",
            "foldseek": "unfiltered_foldseek_check",
            "folddisco": "unfiltered_foldseek_check",
            "kofamscan": "reaction_rhea_check",
        }[tool]
        if tool == "trembl":
            sequence_actions = [
                action
                for action in actions
                if action.action_type in {"unfiltered_blast_check", "blast_rerun"}
            ]
            return not any(
                action.evidence_added for action in sequence_actions
            )
        if tool == "diamond":
            sequence_actions = [
                action
                for action in actions
                if action.action_type
                in {"unfiltered_blast_check", "blast_rerun", "trembl_blast_rerun"}
            ]
            return not any(action.evidence_added for action in sequence_actions)
        if tool == "kofamscan":
            return not any(
                action.evidence_added
                for action in actions
                if action.action_type in {"reaction_rhea_check", "domain_signal_check"}
            )
        if tool == "folddisco":
            return not any(
                action.evidence_added
                for action in actions
                if action.action_type in {"unfiltered_foldseek_check", "foldseek_rerun"}
            )
        return not any(
            action.action_type == existing_action and action.evidence_added
            for action in actions
        )

    def _should_scan_domains(
        self,
        actions: list[FollowUpAction],
        result: VerificationResult,
        packet: ProteinPacket,
    ) -> bool:
        if not self.enable_domain_scans:
            return False
        if result.curation_decision != "REVIEW":
            return False
        if any(action.action_type == "domain_signal_check" and action.evidence_added for action in actions):
            return False
        text = _result_need_text(result)
        if any(term in text for term in ("domain", "motif", "active-site", "active site", "catalytic residue")):
            return True
        if result.evidence_tier in {"model_only", "broad_signal", "insufficient"}:
            return True
        return not _domain_terms(packet) and not _active_site_hints(packet)

    def _should_check_active_site(
        self,
        actions: list[FollowUpAction],
        result: VerificationResult,
        packet: ProteinPacket,
    ) -> bool:
        if not self.enable_active_site_checks:
            return False
        if result.curation_decision != "REVIEW":
            return False
        if _action_attempted(actions, "active_site_conservation_check"):
            return False
        if result.final_call in {"", "not_an_enzyme", "enzyme_unspecified"}:
            return False
        if not _looks_like_full_ec(result.final_call):
            return False
        if any(
            action.action_type == "active_site_conservation_check" and action.evidence_added
            for action in actions
        ):
            return False
        has_hit_accession = any(
            _prediction_accession(prediction)
            for predictions in packet.tool_predictions.values()
            for prediction in predictions
        )
        if not has_hit_accession:
            return False
        text = _result_need_text(result)
        if any(term in text for term in ("active-site", "active site", "binding site", "catalytic residue", "substrate")):
            return True
        return result.evidence_tier in {"curated_homology", "homology_structure", "broad_signal"}

    def _attach_followup_display_fields(
        self,
        result: VerificationResult,
        initial_result: VerificationResult,
        actions: list[FollowUpAction],
        evidence: list[FollowUpEvidence],
        *,
        round_summaries: list[str] | None = None,
    ) -> None:
        round_summaries = round_summaries or [
            _round_summary(1, initial_result),
            _round_summary(2, result),
        ]
        result.followup_round1_summary = (
            f"Round 1: {initial_result.curation_decision} / {initial_result.final_call} "
            f"({initial_result.confidence}, {initial_result.evidence_tier})."
        )
        result.followup_round2_summary = (
            f"Round {len(round_summaries)}: {result.curation_decision} / {result.final_call} "
            f"({result.confidence}, {result.evidence_tier})."
        )
        result.followup_round_summaries = round_summaries
        result.followup_completed_rounds = max(1, len(round_summaries))
        result.followup_added_evidence_summary = _added_evidence_summary(actions, evidence)
        result.followup_candidate_evidence_summary = _candidate_evidence_summary(actions, evidence)
        result.followup_seal_grade_evidence_summary = _seal_grade_evidence_summary(actions, evidence)
        result.followup_no_improvement_reasons = _no_improvement_reasons(
            result,
            actions,
            evidence,
            initial_result=initial_result,
        )
        result.followup_remaining_gates = _remaining_followup_gates(result, actions)
        result.followup_runtime_seconds = round(
            sum(float(action.runtime_seconds or 0) for action in actions),
            3,
        )
        result.followup_rerun_runtime_seconds = round(
            sum(
                float(action.runtime_seconds or 0)
                for action in actions
                if action.action_type
                in {
                    "blast_rerun",
                    "trembl_blast_rerun",
                    "diamond_rerun",
                    "kofamscan_scan",
                    "foldseek_rerun",
                    "folddisco_rerun",
                }
            ),
            3,
        )

    def _rerun_dir(self, protein_id: str, tool: str, round_number: int = 2) -> Path:
        return (
            self.job_dir
            / "followup_reruns"
            / re.sub(r"[^A-Za-z0-9_.-]+", "_", protein_id).strip("._-")
            / f"round_{round_number}"
            / tool
        )

    def _check_unfiltered_foldseek(
        self, packet: ProteinPacket, result: VerificationResult
    ) -> tuple[FollowUpAction, list[FollowUpEvidence], list[dict[str, Any]]]:
        trigger = "First-pass result needs more structural support."
        if _has_supportive_tool(result, "foldseek"):
            return (
                FollowUpAction(
                    action_type="unfiltered_foldseek_check",
                    status="skipped",
                    trigger=trigger,
                    summary="Filtered Foldseek already supports the selected candidate.",
                ),
                [],
                [],
            )

        path = self._unfiltered_path("foldseek")
        if not path:
            return (
                FollowUpAction(
                    action_type="unfiltered_foldseek_check",
                    status="unavailable",
                    trigger=trigger,
                    summary="No unfiltered Foldseek file was available for local follow-up.",
                    next_tool_if_unresolved="Predict or provide a structure, then run Foldseek against curated structures.",
                ),
                [],
                [],
            )

        try:
            predictions = [
                _mark_followup(prediction, "unfiltered_foldseek_check")
                for prediction in self._unfiltered_predictions("foldseek", path, packet.protein_id)
                if _is_useful_foldseek_prediction(prediction)
            ]
        except Exception as exc:  # noqa: BLE001
            return (
                FollowUpAction(
                    action_type="unfiltered_foldseek_check",
                    status="failed",
                    trigger=trigger,
                    input_source=str(path),
                    summary=f"Could not inspect unfiltered Foldseek results: {exc}",
                    next_tool_if_unresolved="Re-run Foldseek and verify that the annotated TSV can be parsed.",
                ),
                [],
                [],
            )

        if not predictions:
            return (
                FollowUpAction(
                    action_type="unfiltered_foldseek_check",
                    status="skipped",
                    trigger=trigger,
                    input_source=str(path),
                    summary="Unfiltered Foldseek contained no relaxed EC-bearing structural hit worth adding.",
                    next_tool_if_unresolved="Run stronger structure prediction or active-site comparison.",
                ),
                [],
                [],
            )

        evidence = [_prediction_evidence("unfiltered Foldseek", prediction) for prediction in predictions[:3]]
        return (
            FollowUpAction(
                action_type="unfiltered_foldseek_check",
                status="succeeded",
                trigger=trigger,
                input_source=str(path),
                evidence_added=True,
                summary=f"Added {len(predictions)} relaxed Foldseek annotation signal(s).",
                next_tool_if_unresolved="If still REVIEW, run active-site/substrate checks.",
            ),
            evidence,
            predictions,
        )

    def _check_reaction_rhea(
        self, packet: ProteinPacket, result: VerificationResult
    ) -> tuple[FollowUpAction, list[FollowUpEvidence], list[dict[str, Any]]]:
        trigger = "First-pass result lacks explicit reaction-level support."
        candidate = _first_full_ec([result.final_call, *packet.candidate_calls])
        if not candidate:
            return (
                FollowUpAction(
                    action_type="reaction_rhea_check",
                    status="skipped",
                    trigger=trigger,
                    summary="No full EC candidate was available for reaction-level lookup.",
                    next_tool_if_unresolved="Resolve a full EC candidate before reaction-level checking.",
                ),
                [],
                [],
            )

        ec_info = self._ec_dict_data().get(candidate)
        if not ec_info:
            return (
                FollowUpAction(
                    action_type="reaction_rhea_check",
                    status="unavailable",
                    trigger=trigger,
                    input_source=str(self.ref_dir / "ec_dict.json"),
                    summary=f"No local EC/Rhea entry was found for {candidate}.",
                    next_tool_if_unresolved="Use BRENDA/Rhea/UniProt reaction pages or active-site evidence.",
                ),
                [],
                [],
            )

        rhea_ids = ec_info[1] if len(ec_info) > 1 else []
        go_terms = ec_info[2] if len(ec_info) > 2 else []
        go_names = ec_info[3] if len(ec_info) > 3 else []
        reaction_text = ec_info[5][0] if len(ec_info) > 5 and ec_info[5] else str(ec_info[0])
        substrates, cofactors = _reaction_participants(reaction_text)
        support_types = ["reaction_equation" if reaction_text else "context_only"]
        if rhea_ids:
            support_types.append("rhea_mapping")
        if substrates or cofactors:
            support_types.append("substrate_cofactor_context")
        reaction_evidence = {
            "ec_id": candidate,
            "ec_name": ec_info[0],
            "rhea_ids": rhea_ids,
            "reaction_equations": [reaction_text] if reaction_text else [],
            "go_terms": go_terms,
            "go_names": go_names,
            "substrates": substrates,
            "cofactors": cofactors,
            "catalytic_residue_hints": _active_site_hints(packet),
            "active_site_motifs": _active_site_hints(packet),
            "support_types": support_types,
            "evidence_source": "local ec_dict.json",
            "evidence_summary": _reaction_summary(candidate, ec_info[0], reaction_text, rhea_ids, substrates, cofactors),
        }
        prediction = {
            "tool": "reaction_check",
            "EC_ID": candidate,
            "EC_description": ec_info[0],
            "Rhea_ID": rhea_ids,
            "Rhea_description": reaction_text,
            "GO_term": go_terms,
            "GO_name": go_names[0] if go_names else "",
            "reaction_equation": reaction_text,
            "reaction_evidence": reaction_evidence,
            "substrates": substrates,
            "cofactors": cofactors,
            "active_site_motifs": reaction_evidence["active_site_motifs"],
            "followup_source": "local_ec_rhea_lookup",
        }
        evidence = FollowUpEvidence(
            source="local EC/Rhea lookup",
            evidence_type="reaction_level",
            candidate_call=candidate,
            evidence_added=True,
            summary=reaction_evidence["evidence_summary"],
            metrics={
                "rhea_ids": rhea_ids,
                "go_terms": go_terms,
                "reaction_equation": reaction_text,
                "substrates": substrates,
                "cofactors": cofactors,
                "active_site_motifs": reaction_evidence["active_site_motifs"],
            },
            rhea_ids=[str(value) for value in rhea_ids],
        )
        return (
            FollowUpAction(
                action_type="reaction_rhea_check",
                status="succeeded",
                trigger=trigger,
                input_source=str(self.ref_dir / "ec_dict.json"),
                evidence_added=True,
                summary=f"Added local reaction context for {candidate}: {reaction_evidence['evidence_summary']}",
                next_tool_if_unresolved="If still REVIEW, run active-site/substrate/cofactor checks.",
            ),
            [evidence],
            [prediction],
        )

    def _check_domain_signal(
        self, packet: ProteinPacket, result: VerificationResult
    ) -> tuple[FollowUpAction, list[FollowUpEvidence], list[dict[str, Any]]]:
        trigger = "First-pass result needs domain/family specificity."
        domain_terms = _domain_terms(packet)
        active_site_hints = _active_site_hints(packet)
        if not domain_terms and not active_site_hints:
            return (
                FollowUpAction(
                    action_type="domain_signal_check",
                    status="unavailable",
                    trigger=trigger,
                    summary="No Pfam/InterPro/PROSITE-like domain or active-site signal was present in the selected outputs.",
                    next_tool_if_unresolved="Run Pfam/InterProScan/PROSITE/SMART comparison before sealing.",
                ),
                [],
                [],
            )
        evidence = [
            FollowUpEvidence(
                source="selected SYNAPS domain outputs",
                evidence_type="domain_signal",
                candidate_call=result.final_call,
                evidence_added=True,
                summary=f"Domain/family hint: {term}",
            )
            for term in domain_terms[:3]
        ]
        evidence.extend(
            FollowUpEvidence(
                source="selected SYNAPS motif outputs",
                evidence_type="active_site_motif",
                candidate_call=result.final_call,
                evidence_added=True,
                summary=f"Active-site / motif hint: {hint}",
            )
            for hint in active_site_hints[:3]
        )
        domain_payloads = [
            {
                "source": "selected SYNAPS outputs",
                "domain_id": _domain_id(term),
                "domain_name": _domain_name(term),
                "evidence_type": _domain_evidence_type(term),
                "active_site_motifs": active_site_hints,
                "catalytic_residue_hints": active_site_hints,
                "supports_final_call": "partial",
                "evidence_summary": f"Domain/motif evidence captured from selected outputs: {term}",
            }
            for term in domain_terms[:3]
        ]
        if active_site_hints and not domain_payloads:
            domain_payloads.append(
                {
                    "source": "selected SYNAPS outputs",
                    "domain_id": "",
                    "domain_name": "active-site / motif hint",
                    "evidence_type": "active_site_motif",
                    "active_site_motifs": active_site_hints,
                    "catalytic_residue_hints": active_site_hints,
                    "supports_final_call": "partial",
                    "evidence_summary": "Active-site or catalytic-residue hints were captured from selected outputs.",
                }
            )
        predictions = [
            {
                "tool": "domain_check",
                "pfam_prediction": payload["domain_id"] or payload["domain_name"],
                "pfam_description": payload["evidence_summary"],
                "domain_evidence": payload,
                "active_site_motifs": active_site_hints,
                "catalytic_residue_hints": active_site_hints,
                "followup_source": "domain_signal_check",
            }
            for payload in domain_payloads
        ]
        return (
            FollowUpAction(
                action_type="domain_signal_check",
                status="succeeded",
                trigger=trigger,
                evidence_added=True,
                summary=f"Captured {len(evidence)} existing domain/motif hint(s).",
                next_tool_if_unresolved="If broad only, run targeted domain and active-site comparison.",
            ),
            evidence,
            predictions,
        )

    def _unfiltered_path(self, tool: str) -> Path | None:
        candidates: list[Path] = []
        input_mode = str(self.manifest.get("input_mode") or "")
        if input_mode == "example":
            candidates.append(config.EXAMPLE_ROOT / "tool_predictions" / f"{tool}_hits_unfiltered.tsv")
        if input_mode == "compiled" and self.manifest.get("compiled_json"):
            candidates.append(
                Path(str(self.manifest["compiled_json"])).parent / f"{tool}_hits_unfiltered.tsv"
            )
        tool_file = (self.manifest.get("tool_files") or {}).get(tool)
        if tool_file:
            path = Path(str(tool_file))
            candidates.append(Path(str(path).replace("_filtered.tsv", "_unfiltered.tsv")))
            candidates.append(path.with_name(path.name.replace("filtered", "unfiltered")))
        for path in candidates:
            if path.exists():
                return path
        return None

    def _mapping_file(self) -> Path | None:
        if self.manifest.get("mapping_file"):
            return Path(str(self.manifest["mapping_file"]))
        if str(self.manifest.get("input_mode") or "") == "example":
            return config.EXAMPLE_ROOT / "processed_input" / "20_unknown_function_bacteria_protein_ID_map.json"
        if self.manifest.get("compiled_json"):
            compiled_dir = Path(str(self.manifest["compiled_json"])).parent
            candidates = list(compiled_dir.parent.glob("processed_input/*protein_ID_map.json"))
            if candidates:
                return candidates[0]
        return None

    def _unfiltered_predictions(
        self, tool: str, path: Path, protein_id: str
    ) -> list[dict[str, Any]]:
        cache_key = f"{tool}:{path}"
        if cache_key not in self._unfiltered_cache:
            if not self.mapping_file or not self.mapping_file.exists():
                raise ValueError("protein_ID_map.json is required to map unfiltered hits")
            records = normalize_inputs(
                selected_tools=[tool],
                ref_dir=self.ref_dir,
                mapping_file=self.mapping_file,
                tool_files={tool: path},
                min_probabilities=self.min_probabilities,
            )
            self._unfiltered_cache[cache_key] = records
        record = self._unfiltered_cache[cache_key].get(protein_id, {})
        return [dict(item) for item in record.get("predictions", [])]

    def _ec_dict_data(self) -> dict[str, list[Any]]:
        if self._ec_dict is None:
            self._ec_dict = json.loads((self.ref_dir / "ec_dict.json").read_text())
        return self._ec_dict


def _augment_packet(packet: ProteinPacket, added_predictions: list[dict[str, Any]]) -> ProteinPacket:
    predictions = _dedupe_predictions(
        [
            dict(prediction)
            for tool_predictions in packet.tool_predictions.values()
            for prediction in tool_predictions
        ]
        + [dict(prediction) for prediction in added_predictions]
    )
    record = {
        "description": packet.description,
        "protein_length": packet.protein_length,
        "predictions": predictions,
    }
    summaries = summarize_predictions(predictions)
    candidates = _merge_candidates(build_candidates(record), packet.candidate_calls)
    selected_tools = list(dict.fromkeys([*packet.selected_tools, *[p["tool"] for p in added_predictions]]))
    return ProteinPacket(
        protein_id=packet.protein_id,
        species=packet.species,
        description=packet.description,
        protein_length=packet.protein_length,
        input_metadata=packet.input_metadata,
        selected_tools=selected_tools,
        candidate_calls=candidates,
        tool_predictions={summary["tool"]: summary["predictions"] for summary in summaries},
        tool_summaries=summaries,
    )


def _has_supportive_tool(result: VerificationResult, tool: str) -> bool:
    return any(
        verdict.tool == tool and verdict.tool_verdict == "supportive"
        for verdict in result.tool_verdicts
    )


def _needs_sequence_followup(result: VerificationResult, packet: ProteinPacket) -> bool:
    text = _result_need_text(result)
    if any(term in text for term in ("blast", "homology", "swiss-prot", "sequence")):
        return True
    if result.evidence_tier in {"model_only", "broad_signal", "insufficient"}:
        return True
    return not any(summary.get("tool") == "blast" for summary in packet.tool_summaries)


def _build_rerun_plan(
    tool: str, result: VerificationResult, packet: ProteinPacket
) -> dict[str, Any]:
    """Convert verifier feedback into a safe local-tool rerun profile.

    The LLM/verifier can influence which preset profile is used, but it cannot
    generate arbitrary commands. This gives us an agentic feedback loop while
    keeping execution bounded and reproducible.
    """
    reasons = set(classify_review_reasons(result.model_dump(exclude_none=True)))
    feedback = _rerun_feedback_items(result, tool)
    text = _result_need_text(result)
    candidates = _candidate_focus_terms(result, packet)

    if tool in {"blast", "trembl", "diamond"}:
        profile = "standard"
        reason = "Default sequence-homology rerun profile."
        if tool == "trembl":
            profile = "unreviewed_expansion"
            reason = "Verifier feedback indicates missing curated homology; expand search to TrEMBL as recall evidence."
        elif tool == "diamond":
            profile = "relaxed_homology"
            reason = "Verifier feedback indicates missing sequence support; use DIAMOND for high-recall local homology search."
        elif "tool_conflict" in reasons or "conflict" in text:
            profile = "strict_curated"
            reason = "Verifier feedback reports conflicting evidence; use a stricter curated-homology profile."
        elif reasons & {"missing_homology", "insufficient"} or "no hit" in text:
            profile = "relaxed_homology"
            reason = "Verifier feedback reports missing homology; use lower recall thresholds to recover distant hits."
        elif reasons & {"model_only", "broad_family_only"} or result.evidence_tier in {"model_only", "broad_signal"}:
            profile = "candidate_focused"
            reason = "Specific function is only proposed or broad; retrieve more candidate-focused homology support."
        return {
            "tool": tool,
            "profile": profile,
            "reason": reason,
            "feedback_used": feedback,
            "candidate_focus": candidates,
        }

    profile = "standard"
    reason = "Default structure rerun profile."
    if "tool_conflict" in reasons or "conflict" in text:
        profile = "strict_structure"
        reason = "Verifier feedback reports conflict; use stricter structural evidence thresholds."
    elif reasons & {"missing_structure", "insufficient"} or "no structure" in text:
        profile = "relaxed_structure"
        reason = "Verifier feedback reports missing structure evidence; use a higher-recall Foldseek profile."
    elif reasons & {"model_only", "broad_family_only"} or result.evidence_tier in {"model_only", "broad_signal"}:
        profile = "candidate_focused_structure"
        reason = "Function remains a candidate; retrieve more structure evidence around the proposed candidate."
    return {
        "tool": tool,
        "profile": profile,
        "reason": reason,
        "feedback_used": feedback,
        "candidate_focus": candidates,
    }


def _rerun_feedback_items(result: VerificationResult, tool: str) -> list[str]:
    keywords = {
        "blast": ("blast", "homology", "sequence", "swiss-prot", "similarity"),
        "trembl": ("blast", "homology", "sequence", "trembl", "uniparc", "mgnify"),
        "foldseek": ("foldseek", "structure", "structural", "pdb", "fold"),
    }.get(tool, ())
    raw_items = [
        *result.evidence_gaps,
        *result.failed_checks,
        *result.not_evaluated_checks,
        *result.recommended_next_actions,
    ]
    selected = [
        str(item)
        for item in raw_items
        if item and (not keywords or any(keyword in str(item).lower() for keyword in keywords))
    ]
    if not selected:
        selected = [
            item
            for item in [
                result.curation_reason,
                result.final_decision_reason,
                result.confidence_reason,
            ]
            if item
        ]
    return selected[:5]


def _candidate_focus_terms(result: VerificationResult, packet: ProteinPacket) -> list[str]:
    values: list[str] = []
    for value in [result.final_call, *result.candidate_calls, *packet.candidate_calls]:
        text = str(value or "").strip()
        if not text or text in {"not_an_enzyme", "enzyme_unspecified"}:
            continue
        if text not in values:
            values.append(text)
    for candidate in result.specific_ec_candidates:
        if candidate.ec_id and candidate.ec_id not in values:
            values.append(candidate.ec_id)
        if candidate.name and candidate.name not in values:
            values.append(candidate.name)
    return values[:8]


def _followup_targets(result: VerificationResult, packet: ProteinPacket) -> set[str]:
    """Map REVIEW reason categories to local follow-up actions.

    This keeps the loop targeted: model-only or broad-family cases need independent
    homology/structure/reaction/domain evidence, while a narrowly missing gate only
    triggers the corresponding cheap local check.
    """
    reasons = set(classify_review_reasons(result.model_dump(exclude_none=True)))
    targets: set[str] = set()
    if reasons & {"missing_homology", "model_only", "broad_family_only", "tool_conflict"}:
        targets.add("homology")
    if reasons & {"missing_structure", "model_only", "broad_family_only", "tool_conflict"}:
        targets.add("structure")
    if reasons & {"missing_reaction_evidence", "model_only", "broad_family_only"}:
        targets.add("reaction")
    if reasons & {"missing_domain_or_active_site", "model_only", "broad_family_only"}:
        targets.add("domain")
    if not targets:
        if _needs_sequence_followup(result, packet):
            targets.add("homology")
        if _needs_structure_followup(result, packet):
            targets.add("structure")
        targets.add("reaction")
        targets.add("domain")
    return targets


def _needs_structure_followup(result: VerificationResult, packet: ProteinPacket) -> bool:
    text = _result_need_text(result)
    if any(term in text for term in ("foldseek", "structure", "structural")):
        return True
    if result.evidence_tier in {"model_only", "broad_signal", "insufficient"}:
        return True
    return not any(summary.get("tool") == "foldseek" for summary in packet.tool_summaries)


def _result_need_text(result: VerificationResult) -> str:
    fields = [
        result.curation_reason,
        result.final_decision_reason,
        result.confidence_reason,
        *result.evidence_gaps,
        *result.failed_checks,
        *result.not_evaluated_checks,
        *result.recommended_next_actions,
    ]
    return " ".join(str(item) for item in fields if item).lower()


def _added_evidence_summary(
    actions: list[FollowUpAction], evidence: list[FollowUpEvidence]
) -> list[str]:
    values: list[str] = []
    for action in actions:
        if action.evidence_added:
            summary = action.top_hit_summary or action.summary
            values.append(f"{action.action_type}: {summary}")
    if values:
        return values
    return [item.summary for item in evidence if item.evidence_added and item.summary][:5]


def _candidate_evidence_summary(
    actions: list[FollowUpAction], evidence: list[FollowUpEvidence]
) -> list[str]:
    """Summarise evidence that can propose or refine a candidate but may not seal it."""
    values: list[str] = []
    for action in actions:
        if not action.evidence_added:
            continue
        summary = action.top_hit_summary or action.summary
        if summary:
            values.append(f"{action.action_type}: {summary}")
    for item in evidence:
        if not item.evidence_added or not item.summary:
            continue
        label = f"{item.source}: {item.summary}"
        if label not in values:
            values.append(label)
    return list(dict.fromkeys(values))[:8]


def _seal_grade_evidence_summary(
    actions: list[FollowUpAction], evidence: list[FollowUpEvidence]
) -> list[str]:
    """Identify local follow-up evidence components strong enough to support sealing.

    This is intentionally conservative. Reaction dictionary context or broad domain
    hints are useful candidate evidence, but they are not labelled seal-grade by
    themselves.
    """
    values: list[str] = []
    for item in evidence:
        if not item.evidence_added:
            continue
        evidence_type = str(item.evidence_type or "").lower()
        metrics = item.metrics or {}
        if "homology" in evidence_type and _strong_sequence_metrics(metrics):
            values.append(f"Strong sequence evidence: {item.summary}")
        elif "structure" in evidence_type and _strong_structure_metrics(metrics):
            values.append(f"Strong structure evidence: {item.summary}")
        elif evidence_type in {"active_site_conservation", "active_site_motif"}:
            values.append(f"Active-site evidence: {item.summary}")
    for action in actions:
        if (
            action.evidence_added
            and action.action_type == "active_site_conservation_check"
            and action.summary
        ):
            values.append(f"Active-site evidence: {action.summary}")
    return list(dict.fromkeys(values))[:6]


def _no_improvement_reasons(
    result: VerificationResult,
    actions: list[FollowUpAction],
    evidence: list[FollowUpEvidence],
    *,
    initial_result: VerificationResult,
) -> list[str]:
    if not result.followup_triggered:
        return ["Follow-up was not triggered because the first-pass decision did not require it."]
    if result.followup_decision_change not in {"", "no_change", "no_new_evidence"}:
        return []

    reasons: list[str] = []
    if not any(action.action_type.endswith("_rerun") for action in actions):
        reasons.append(
            "No executable local rerun was attempted; the loop only inspected existing outputs or local lookup tables."
        )
    unavailable = [
        action.action_type.replace("_", " ")
        for action in actions
        if action.status == "unavailable"
    ]
    if unavailable:
        reasons.append("Missing local capability: " + ", ".join(list(dict.fromkeys(unavailable))[:5]) + ".")
    no_hit_actions = [
        action.action_type.replace("_", " ")
        for action in actions
        if action.status == "skipped"
        and not action.evidence_added
        and any(
            phrase in action.summary.lower()
            for phrase in ("no hits", "no ec/go", "no relaxed", "no full ec", "no ec-bearing")
        )
    ]
    if no_hit_actions:
        reasons.append(
            "Follow-up found no usable EC/GO/Rhea-linked evidence from: "
            + ", ".join(list(dict.fromkeys(no_hit_actions))[:5])
            + "."
        )
    if evidence and not _seal_grade_evidence_summary(actions, evidence):
        reasons.append(
            "New evidence was candidate-level only; it did not satisfy the stricter seal-grade homology/structure/active-site gates."
        )
    if result.curation_decision == "REVIEW":
        gaps = _remaining_followup_gates(result, actions)
        if gaps:
            reasons.append("Remaining gate(s): " + "; ".join(gaps[:3]))
    if not reasons and initial_result.curation_decision == result.curation_decision:
        reasons.append("Follow-up did not materially change the evidence tier or final curation decision.")
    return list(dict.fromkeys(reason for reason in reasons if reason))[:6]


def _remaining_followup_gates(
    result: VerificationResult, actions: list[FollowUpAction]
) -> list[str]:
    gates: list[str] = []
    combined = " ".join(
        str(item)
        for item in [
            result.reaction_check_reason,
            *result.evidence_gaps,
            *result.failed_checks,
            *result.not_evaluated_checks,
            *result.recommended_next_actions,
        ]
        if item
    ).lower()
    if any(term in combined for term in ("homology", "blast", "swiss-prot", "sequence")):
        gates.append("curated sequence-homology support")
    if any(term in combined for term in ("structure", "foldseek", "pdb", "structural")):
        gates.append("structure similarity support")
    if any(term in combined for term in ("reaction", "rhea", "substrate", "cofactor")):
        gates.append("reaction/substrate/cofactor support")
    if any(term in combined for term in ("domain", "motif", "active-site", "active site", "catalytic residue")):
        gates.append("domain/motif/active-site support")
    for action in actions:
        if action.status == "unavailable" and action.next_tool_if_unresolved:
            if "TrEMBL" in action.next_tool_if_unresolved or "UniPARC" in action.next_tool_if_unresolved:
                gates.append("broader sequence database search")
            if "Pfam" in action.next_tool_if_unresolved or "InterProScan" in action.next_tool_if_unresolved:
                gates.append("domain/motif scan")
            if "active-site" in action.next_tool_if_unresolved or "substrate" in action.next_tool_if_unresolved:
                gates.append("active-site/substrate validation")
    return list(dict.fromkeys(gates))[:6]


def _round_summary(round_number: int, result: VerificationResult) -> str:
    return (
        f"Round {round_number}: {result.curation_decision} / {result.final_call} "
        f"({result.confidence}, {result.evidence_tier})."
    )


def _stamp_round(
    action: FollowUpAction,
    evidence: list[FollowUpEvidence],
    round_number: int,
) -> None:
    action.round_number = round_number
    for item in evidence:
        item.round_number = round_number


def _strong_sequence_metrics(metrics: Mapping[str, Any]) -> bool:
    evalue = _maybe_float(metrics.get("evalue"))
    bitscore = _maybe_float(metrics.get("bitscore"))
    return (
        _float(metrics.get("pident")) >= 60
        and _float(metrics.get("qcovs")) >= 80
        and ((evalue is not None and evalue <= 1e-5) or (bitscore is not None and bitscore >= 150))
    )


def _strong_structure_metrics(metrics: Mapping[str, Any]) -> bool:
    return (
        _float(metrics.get("bits")) >= 150
        and _float(metrics.get("qtmscore")) >= 0.8
        and _float(metrics.get("ttmscore")) >= 0.8
    )


def _action_attempted(actions: list[FollowUpAction], action_type: str) -> bool:
    return any(action.action_type == action_type for action in actions)


def _has_evidence_action(actions: list[FollowUpAction], action_type: str) -> bool:
    return any(action.action_type == action_type and action.evidence_added for action in actions)


def _rerun_profile_attempted(
    actions: list[FollowUpAction],
    action_type: str,
    rerun_plan: Mapping[str, Any],
) -> bool:
    profile = str(rerun_plan.get("profile") or "")
    return any(
        action.action_type == action_type
        and str(action.rerun_profile or "") == profile
        for action in actions
    )


def _mark_followup(prediction: dict[str, Any], source: str) -> dict[str, Any]:
    marked = dict(prediction)
    marked["followup_source"] = source
    return marked


def _is_useful_blast_prediction(prediction: Mapping[str, Any]) -> bool:
    if not _has_ec(prediction):
        return False
    return (
        _float(prediction.get("pident")) >= 60
        and _float(prediction.get("qcovs")) >= 80
        and (_float(prediction.get("evalue")) <= 1e-5 or _float(prediction.get("bitscore")) >= 150)
    )


def _is_useful_foldseek_prediction(prediction: Mapping[str, Any]) -> bool:
    if not _has_ec(prediction):
        return False
    return (
        _float(prediction.get("qtmscore")) >= 0.8
        and _float(prediction.get("ttmscore")) >= 0.8
        and _float(prediction.get("bits")) >= 150
    )


def _has_ec(prediction: Mapping[str, Any]) -> bool:
    ec_value = prediction.get("EC_ID")
    if isinstance(ec_value, list):
        return any(value and value != "0.0.0.0" for value in ec_value)
    return bool(ec_value and ec_value != "0.0.0.0")


def _prediction_evidence(source: str, prediction: Mapping[str, Any]) -> FollowUpEvidence:
    ec_values = _ec_values(prediction)
    candidate = ec_values[0] if ec_values else ""
    metrics = {
        key: prediction.get(key)
        for key in ("pident", "qcovs", "evalue", "bitscore", "bits", "qtmscore", "ttmscore")
        if prediction.get(key) not in {None, ""}
    }
    summary = f"{source} found {candidate or 'EC-linked evidence'}"
    if metrics:
        summary = f"{summary} with " + ", ".join(f"{key}={value}" for key, value in metrics.items())
    return FollowUpEvidence(
        source=source,
        evidence_type="homology_structure" if "Foldseek" in source else "homology",
        candidate_call=candidate,
        evidence_added=True,
        summary=summary,
        metrics=metrics,
    )


def _ec_values(prediction: Mapping[str, Any]) -> list[str]:
    ec_value = prediction.get("EC_ID")
    if isinstance(ec_value, list):
        return [str(value) for value in ec_value if value]
    if ec_value:
        return [str(ec_value)]
    return []


def _prediction_accession(prediction: Mapping[str, Any]) -> str:
    for key in ("uniprot_acc", "target_id", "hit_id", "sseqid", "target"):
        value = str(prediction.get(key) or "")
        if re.search(r"\b([OPQ][0-9][A-Z0-9]{3}[0-9]|A0A[A-Z0-9]{7})\b", value):
            return value
    return ""


def _first_full_ec(values: Iterable[str]) -> str:
    for value in values:
        text = str(value or "")
        if _looks_like_full_ec(text):
            return text
    return ""


def _looks_like_full_ec(value: str) -> bool:
    parts = value.split(".")
    return len(parts) == 4 and all(part.isdigit() for part in parts)


def _domain_terms(packet: ProteinPacket) -> list[str]:
    terms: list[str] = []
    for summary in packet.tool_summaries:
        for term in summary.get("top_pfam_terms", []) or []:
            if term not in terms:
                terms.append(str(term))
    for tool_predictions in packet.tool_predictions.values():
        for prediction in tool_predictions:
            for key in ("pfam_prediction", "pfam_description", "interpro_id", "prosite_id"):
                value = prediction.get(key)
                if value and str(value) not in terms:
                    terms.append(str(value))
    return terms


def _domain_id(value: str) -> str:
    match = re.search(r"\b(PF\d{5}|IPR\d{6}|PS\d{5}|SM\d{5})\b", str(value))
    return match.group(1) if match else ""


def _domain_name(value: str) -> str:
    return re.sub(r"\b(PF\d{5}|IPR\d{6}|PS\d{5}|SM\d{5})\b", "", str(value)).strip(" ():-")


def _domain_evidence_type(value: str) -> str:
    text = str(value)
    if "IPR" in text:
        return "interpro"
    if "PS" in text:
        return "prosite"
    if "SM" in text:
        return "smart"
    if "PF" in text:
        return "pfam"
    return "context_only"


def _reaction_participants(reaction_text: str) -> tuple[list[str], list[str]]:
    if not reaction_text:
        return [], []
    text = re.sub(r"^Catalysis of (the )?(reversible )?reaction:\s*", "", reaction_text, flags=re.I)
    text = text.rstrip(".")
    sides = re.split(r"\s+=\s+|\s+<=>\s+|\s+=>\s+", text, maxsplit=1)
    raw_terms = re.split(r"\s+\+\s+", sides[0] if sides else text)
    skip = {"h+", "h2o", "water", "phosphate", "diphosphate", "orthophosphate"}
    cofactor_markers = {
        "atp",
        "adp",
        "amp",
        "nad+",
        "nadh",
        "nadp+",
        "nadph",
        "coa",
        "fad",
        "fadh2",
        "gdp",
        "gtp",
        "ctp",
        "utp",
        "udp",
    }
    substrates: list[str] = []
    cofactors: list[str] = []
    for raw in raw_terms:
        term = raw.strip()
        if not term:
            continue
        normalized = term.lower()
        if normalized in cofactor_markers:
            cofactors.append(term)
            continue
        if normalized in skip or normalized.isdigit():
            continue
        if any(marker in normalized for marker in cofactor_markers):
            cofactors.append(term)
        else:
            substrates.append(term)
    return _unique_strings(substrates)[:6], _unique_strings(cofactors)[:6]


def _active_site_hints(packet: ProteinPacket) -> list[str]:
    hints: list[str] = []
    marker_keys = (
        "active_site",
        "active_site_motif",
        "active_site_residue",
        "catalytic_residue",
        "catalytic_residues",
        "motif",
        "prosite_id",
        "prosite_motif",
    )
    for predictions in packet.tool_predictions.values():
        for prediction in predictions:
            for key in marker_keys:
                value = prediction.get(key)
                if not value:
                    continue
                if isinstance(value, list):
                    hints.extend(str(item) for item in value if item)
                else:
                    hints.append(str(value))
    return _unique_strings(hints)[:5]


def _reaction_summary(
    ec_id: str,
    ec_name: str,
    reaction_text: str,
    rhea_ids: list[Any],
    substrates: list[str],
    cofactors: list[str],
) -> str:
    pieces = [f"{ec_id} {ec_name}".strip()]
    if rhea_ids:
        pieces.append(f"Rhea {', '.join(str(item) for item in rhea_ids[:3])}")
    if reaction_text:
        pieces.append(reaction_text)
    if substrates:
        pieces.append(f"substrate context: {', '.join(substrates[:3])}")
    if cofactors:
        pieces.append(f"cofactor context: {', '.join(cofactors[:3])}")
    return "; ".join(piece for piece in pieces if piece)


def _dedupe_predictions(predictions: list[dict[str, Any]]) -> list[dict[str, Any]]:
    deduped: list[dict[str, Any]] = []
    seen: set[str] = set()
    for prediction in predictions:
        key = json.dumps(prediction, sort_keys=True, default=str)
        if key in seen:
            continue
        seen.add(key)
        deduped.append(prediction)
    return deduped


def _merge_candidates(primary: list[str], secondary: list[str]) -> list[str]:
    values = [value for value in [*primary, *secondary] if value]
    unique = list(dict.fromkeys(values))
    if "not_an_enzyme" in unique:
        unique = [value for value in unique if value != "not_an_enzyme"] + ["not_an_enzyme"]
    return unique


def _unique_strings(values: Iterable[str]) -> list[str]:
    unique: list[str] = []
    seen: set[str] = set()
    for value in values:
        text = str(value or "").strip()
        if not text or text in seen:
            continue
        seen.add(text)
        unique.append(text)
    return unique


def _followup_summary(
    actions: list[FollowUpAction],
    evidence: list[FollowUpEvidence],
    *,
    reran_verifier: bool,
) -> str:
    succeeded = [action for action in actions if action.status == "succeeded"]
    unavailable = [action for action in actions if action.status == "unavailable"]
    evidence_count = sum(1 for item in evidence if item.evidence_added)
    if evidence_count:
        if not reran_verifier:
            return (
                f"Follow-up ran {len(actions)} local check(s) and captured "
                f"{evidence_count} evidence item(s), but no new candidate-level evidence was strong "
                f"enough for a second verifier pass."
            )
        return (
            f"Follow-up ran {len(actions)} local check(s), added {evidence_count} evidence item(s), "
            f"and re-ran verification."
        )
    if unavailable and not succeeded:
        return "Follow-up was triggered, but the required local unfiltered/domain evidence was unavailable."
    return "Follow-up was triggered, but no new local evidence strong enough for a second pass was found."


def _decision_change(initial: VerificationResult, final: VerificationResult) -> str:
    if (
        initial.curation_decision == final.curation_decision
        and initial.final_call == final.final_call
        and initial.confidence == final.confidence
    ):
        return "no_change"
    return (
        f"{initial.curation_decision}/{initial.final_call}/{initial.confidence} -> "
        f"{final.curation_decision}/{final.final_call}/{final.confidence}"
    )


def _float(value: Any) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def _maybe_float(value: Any) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None

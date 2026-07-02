from __future__ import annotations

from webapp import config
from webapp.normalizer import build_candidates, normalize_inputs


ALL_TOOLS = ["blast", "foldseek", "deepgose", "proteinfer", "protrek", "clean"]


def test_raw_inputs_match_compiled_candidate_sets(example_paths):
    raw_records = normalize_inputs(
        selected_tools=ALL_TOOLS,
        ref_dir=config.REFERENCE_DIR,
        mapping_file=example_paths["mapping_file"],
        enzyme_ids_path=example_paths["enzyme_ids"],
        tool_files={tool: example_paths[tool] for tool in ALL_TOOLS},
        min_probabilities={
            "clean": 0.5,
            "deepgose": 0.5,
            "proteinfer": 0.5,
            "protrek": 0.5,
        },
    )
    compiled_records = normalize_inputs(
        selected_tools=ALL_TOOLS,
        ref_dir=config.REFERENCE_DIR,
        compiled_json=example_paths["compiled_json"],
        enzyme_ids_path=example_paths["enzyme_ids"],
    )

    assert set(raw_records) == set(compiled_records)
    assert len(raw_records) == 19
    for protein_id in raw_records:
        raw_candidates = set(build_candidates(raw_records[protein_id]))
        compiled_candidates = set(build_candidates(compiled_records[protein_id]))
        assert compiled_candidates.issubset(raw_candidates)

    assert set(build_candidates(raw_records["CDG20170.1"])) == set(
        build_candidates(compiled_records["CDG20170.1"])
    )
    assert set(build_candidates(raw_records["SPC06240.1"])) == set(
        build_candidates(compiled_records["SPC06240.1"])
    )


def test_tool_filtering_removes_unselected_predictions(example_paths):
    records = normalize_inputs(
        selected_tools=["blast", "foldseek"],
        ref_dir=config.REFERENCE_DIR,
        compiled_json=example_paths["compiled_json"],
        enzyme_ids_path=example_paths["enzyme_ids"],
    )
    cdg = records["CDG20170.1"]
    tools = {prediction["tool"] for prediction in cdg["predictions"]}
    assert tools == {"blast", "foldseek"}


def test_validation_tsv_with_embedded_synaps_result_is_supported(tmp_path):
    validation_tsv = tmp_path / "hypothetical_essential.tsv"
    validation_tsv.write_text(
        "ORF ID\tDescription\tName\tFinal Call\tSYNAPS Result\n"
        "NP_TEST.1_1\thypothetical protein\t-\tES\t"
        "\"{'description': '[protein=hypothetical protein]', 'protein_length': 123, "
        "'predictions': [{'tool': 'deepgose', 'GO_term': 'GO:0003824', "
        "'GO_namespace': 'molecular_function', 'GO_name': 'catalytic activity', "
        "'probability': 0.7}, {'tool': 'protrek', 'GO_term': 'GO:0047407', "
        "'GO_namespace': 'molecular_function', 'GO_name': 'ADP-ribosyl hydrolase', "
        "'probability': 1.0, 'EC_ID': '3.2.2.24'}]}\"\n"
    )

    records = normalize_inputs(
        selected_tools=["deepgose", "protrek"],
        ref_dir=config.REFERENCE_DIR,
        compiled_json=validation_tsv,
    )

    assert set(records) == {"NP_TEST.1_1"}
    record = records["NP_TEST.1_1"]
    assert record["protein_length"] == 123
    assert {prediction["tool"] for prediction in record["predictions"]} == {
        "deepgose",
        "protrek",
    }
    assert record["input_metadata"]["essentiality_call"] == "ES"
    assert "3.2.2.24" in build_candidates(record)

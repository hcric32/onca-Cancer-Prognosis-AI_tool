import re

from onca.agent.glossary import glossary_ids, load_glossary


def test_ids_are_unique_and_well_formed() -> None:
    entries = load_glossary()
    ids = [e.id for e in entries]
    assert len(ids) == len(set(ids))
    assert all(re.fullmatch(r"g:[a-z0-9_]+", i) for i in ids)
    assert {f"g:cx{n}" for n in range(1, 18)} <= glossary_ids()
    assert {"g:wgd", "g:ploidy", "g:percentile", "g:whole_number_input"} <= glossary_ids()


def test_every_entry_has_a_source_and_text() -> None:
    assert all(e.source.strip() and e.text.strip() for e in load_glossary())


def test_required_non_cx_entries_present() -> None:
    required_ids = {
        "g:ploidy",
        "g:baseline",
        "g:fga",
        "g:wgd",
        "g:loh",
        "g:homdel",
        "g:aneuploidy_score",
        "g:arm_call",
        "g:wgii",
        "g:gene_states",
        "g:cin_signatures",
        "g:percentile",
        "g:reference_cohort",
        "g:validation",
        "g:whole_number_input",
        "g:exploratory",
        "g:purity",
    }
    assert required_ids <= glossary_ids()

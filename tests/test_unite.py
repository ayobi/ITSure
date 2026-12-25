import random

from itsure.unite import (FAMILY, GENUS, HOLD_OUT, SPECIES, clean_species, is_name, is_species_name,
                          parse_header)

LINEAGE = ("k__Fungi;p__Ascomycota;c__Sordariomycetes;o__Diaporthales;f__Diaporthaceae;g__Diaporthe;"
           "s__Diaporthe_alnea")
NAMES = ["Fungi", "Ascomycota", "Sordariomycetes", "Diaporthales", "Diaporthaceae", "Diaporthe", "Diaporthe_alnea"]


def test_headers():
    general = f"Diaporthe_alnea|KC343008|SH1078787.10FU|refs|{LINEAGE}"
    assert parse_header(general) == ("KC343008", NAMES)
    assert parse_header(general + "|F|ITS2 Extracted ITS2 sequence (151 bp)") == ("KC343008", NAMES)     # ITSx
    assert parse_header(f"UDB000123|{LINEAGE}|SH1078787.10FU") == ("UDB000123", NAMES)                    # full set
    assert parse_header(f"Name|ABCDEF010000001|SH1078787.10FU|reps|{LINEAGE}")[0] == "SH1078787.10FU"
    assert parse_header("seq1 something")[0] == "seq1 something" and parse_header("")[0] == ""


def test_species_with_a_stray_sp():
    assert clean_species("Fusarium_oxysporum_sp") == "Fusarium_oxysporum"
    for name in ("Fusarium_sp", "Fusarium_cf_sp", "Fusarium_oxysporum", "Fungi_gen_sp"):
        assert clean_species(name) == name


def test_which_names_count():
    for name in ("", "unidentified", "Incertae_sedis", "Hypocreales_fam_Incertae_sedis", "sp"):
        assert not is_name(name)
    assert is_name("Nectriaceae") and is_species_name("Fusarium_oxysporum")
    assert not is_species_name("Fusarium_sp") and not is_species_name("Fusarium_sp.")


def test_held_out_sequences_keep_their_own_taxon():
    rng = random.Random(2)
    records = {}
    for k in range(600):
        g = rng.randrange(40)
        records[f"s{k}"] = ["Fungi", "p", "c", "o", f"f{g // 5}", f"g{g}", f"g{g}_{rng.randrange(4)}"]
    for rank, column in (("species", SPECIES), ("genus", GENUS), ("family", FAMILY)):
        hold_out, _ = HOLD_OUT[rank]
        for seed in range(5):
            held = hold_out(records, seed)
            left = {n[column] for i, n in records.items() if i not in held}
            assert held and {records[i][column] for i in held} <= left
            assert held == hold_out(records, seed)
        if rank != "species":                                # their finer taxon is really gone
            below = {n[column + 1] for i, n in records.items() if i not in held}
            assert not below & {records[i][column + 1] for i in held}

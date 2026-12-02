import pytest
from typer.testing import CliRunner

from aegis.cli import app

runner = CliRunner(env={"_TYPER_FORCE_DISABLE_TERMINAL": "1", "COLUMNS": "160"})


def test_suite_panel_orders_all_tools():
    """Verify that in all tools, Input / Output Options is penultimate and Execution & Debugging is last."""
    commands_to_check = [
        "extract", "filter", "merge", "motifs", "orthology", "overlap",
        "prune", "reformat", "rename", "split", "subset", "summary",
        "summary-genome", "symbols", "tidy", "tidy-genome",
    ]

    for cmd in commands_to_check:
        res = runner.invoke(app, [cmd, "--full-help"])
        assert res.exit_code == 0, f"Command {cmd} --full-help failed: {res.stdout}"
        
        p_io = res.stdout.find("Input / Output Options")
        p_exec = res.stdout.find("Execution & Debugging")
        
        assert p_io != -1, f"Command {cmd} missing 'Input / Output Options' panel"
        assert p_exec != -1, f"Command {cmd} missing 'Execution & Debugging' panel"
        assert p_io < p_exec, f"In {cmd}, IO_PANEL must precede EXEC_PANEL"

        # If Reference FASTA Options is present, it must precede IO_PANEL
        p_fasta = res.stdout.find("Reference FASTA Options")
        if p_fasta != -1:
            assert p_fasta < p_io, f"In {cmd}, Reference FASTA Options must precede IO_PANEL"

        # If Genetic Codes is present, it must precede IO_PANEL
        p_gc = res.stdout.find("Genetic Codes")
        if p_gc != -1:
            assert p_gc < p_io, f"In {cmd}, Genetic Codes must precede IO_PANEL"


def test_suite_exec_panel_quiet_before_verbose():
    """Verify that in all commands, --quiet precedes --verbose in help output."""
    commands_to_check = [
        ["extract", "--help"],
        ["filter", "--help"],
        ["merge", "--help"],
        ["motifs", "--help"],
        ["orthology", "--help"],
        ["overlap", "--help"],
        ["prune", "--help"],
        ["reformat", "--help"],
        ["rename", "--help"],
        ["split", "--help"],
        ["subset", "--help"],
        ["summary", "--help"],
        ["summary-genome", "--help"],
        ["symbols", "--help"],
        ["tidy", "--help"],
        ["tidy-genome", "--help"],
        ["list", "genes", "--help"],
        ["list", "transcripts", "--help"],
    ]

    for cmd_args in commands_to_check:
        res = runner.invoke(app, cmd_args)
        assert res.exit_code == 0
        p_quiet = res.stdout.find("-q, --quiet")
        if p_quiet == -1:
            p_quiet = res.stdout.find("--quiet")
        p_verbose = res.stdout.find("-v, --verbose")
        if p_verbose == -1:
            p_verbose = res.stdout.find("--verbose ")
        assert -1 < p_quiet < p_verbose, f"In {' '.join(cmd_args)}, --quiet must precede --verbose"


def test_extract_mode_default_and_help():
    """Verify extract mode default is ['all'] and doesn't contain 'main'."""
    res = runner.invoke(app, ["extract", "--help"])
    assert res.exit_code == 0
    assert "[default: all]" in res.stdout or "all" in res.stdout
    assert "['all', 'main']" not in res.stdout


def test_orthology_panel_title():
    """Verify orthology does not duplicate 'Output' panel names."""
    res = runner.invoke(app, ["orthology", "--full-help"])
    assert res.exit_code == 0
    assert "Result Filtering & Table Formatting" in res.stdout
    assert "Output & Filtering Options" not in res.stdout


def test_split_write_empty_other_panel():
    """Verify --write-empty-other is in Split Criteria, not Execution & Debugging."""
    res = runner.invoke(app, ["split", "--help"])
    assert res.exit_code == 0
    p_split = res.stdout.find("Split Criteria")
    p_exec = res.stdout.find("Execution & Debugging")
    p_opt = res.stdout.find("--write-empty-other")
    assert -1 < p_split < p_opt < p_exec


def test_separator_aliases():
    """Verify --sep and --separator are accepted across symbols, rename, and list."""
    res_sym = runner.invoke(app, ["symbols", "--help"])
    assert res_sym.exit_code == 0
    assert "--sep" in res_sym.stdout
    assert "--separator" in res_sym.stdout

    res_ren = runner.invoke(app, ["rename", "--help"])
    assert res_ren.exit_code == 0
    assert "--sep" in res_ren.stdout
    assert "--separator" in res_ren.stdout

    res_lg = runner.invoke(app, ["list", "genes", "--help"])
    assert res_lg.exit_code == 0
    assert "--sep" in res_lg.stdout
    assert "--separator" in res_lg.stdout
    assert "with or without extension" in res_lg.stdout


def test_motifs_positional_signature():
    """Verify motifs only takes 2 positional files, and rejects missing -m/--motif gracefully."""
    res = runner.invoke(app, ["motifs", "tests/test_data/input/annotation/minimal.gff3", "tests/test_data/input/fasta/minimal.fasta"])
    assert res.exit_code != 0
    assert "Missing required gene list file" in res.output or "Missing required motif" in res.output


def test_prune_ids_in_pruning_panel():
    """Verify target IDs option is in Pruning Options panel."""
    res = runner.invoke(app, ["prune", "--help"])
    assert res.exit_code == 0
    p_panel = res.stdout.find("Pruning Options")
    p_io = res.stdout.find("Input / Output Options")
    p_ids = res.stdout.find("--ids", p_panel)
    assert -1 < p_panel < p_ids < p_io


def test_motifs_genelist_in_promoter_panel():
    """Verify genelist and header are in Promoter & Motif Options panel."""
    res = runner.invoke(app, ["motifs", "--help"])
    assert res.exit_code == 0
    p_panel = res.stdout.find("Promoter & Motif Options")
    p_genelist = res.stdout.find("--genelist", p_panel)
    p_fasta = res.stdout.find("Reference FASTA Options")
    assert -1 < p_panel < p_genelist < p_fasta


def test_symbols_mapping_in_symbols_panel():
    """Verify symbols file and delimiter options are in Gene Symbol Options panel."""
    res = runner.invoke(app, ["symbols", "--help"])
    assert res.exit_code == 0
    p_panel = res.stdout.find("Gene Symbol Options")
    p_io = res.stdout.find("Input / Output Options")
    p_sym = res.stdout.find("--symbols-file", p_panel)
    assert -1 < p_panel < p_sym < p_io


def test_list_columns_panel_precedes_filtering():
    """Verify Output Columns precedes Filtering Options in list subcommands."""
    for subcmd in ["genes", "transcripts"]:
        res = runner.invoke(app, ["list", subcmd, "--help"])
        assert res.exit_code == 0
        p_cols = res.stdout.find("Output Columns")
        p_filt = res.stdout.find("Filtering Options")
        assert -1 < p_cols < p_filt, f"In list {subcmd}, Output Columns must precede Filtering Options"


def test_extract_panel_order():
    """Verify sequence generation panels precede Output Sequence Header Options."""
    res = runner.invoke(app, ["extract", "--full-help"])
    assert res.exit_code == 0
    p_cds = res.stdout.find("CDS Inference & Reworking")
    p_gc = res.stdout.find("Genetic Codes")
    p_head = res.stdout.find("Output Sequence Header Options")
    p_io = res.stdout.find("Input / Output Options")
    assert -1 < p_cds < p_gc < p_head < p_io


def test_summary_reference_aliases():
    """Verify -ra is available in summary and -rg in summary-genome."""
    res_s = runner.invoke(app, ["summary", "--help"])
    assert res_s.exit_code == 0
    assert "-ra" in res_s.stdout
    assert "--ref-annotation" in res_s.stdout

    res_sg = runner.invoke(app, ["summary-genome", "--help"])
    assert res_sg.exit_code == 0
    assert "-rg" in res_sg.stdout
    assert "--ref-genome" in res_sg.stdout


def test_tidy_coords_panel():
    """Verify tidy groups coordinate options in Coordinate & Phase Options."""
    res = runner.invoke(app, ["tidy", "--full-help"])
    assert res.exit_code == 0
    p_coords = res.stdout.find("Coordinate & Phase Options")
    assert p_coords != -1
    assert "--coordinate-polishing" in res.stdout


PROGRESSIVE_HELP_COMMANDS = [
    (["extract"], "CDS Inference & Reworking", "--infer-missing-cds"),
    (["orthology"], "BLASTp Options", "--skip-all-blasts"),
    (["reformat"], "Coordinate & Phase Options", "--collapse-exons"),
    (["rename"], "Subfeature & Model Options", "--rename-minimal"),
    (["split"], "Organelle Detection", "--mitochondria-chroms"),
    (["subset"], "Reference FASTA Options", "--header-id-tag"),
    (["summary"], "Genetic Codes", "--taxonomy"),
    (["tidy"], "Coordinate & Phase Options", "--reset-phases-zero"),
    (["tidy-genome"], "Coordinate & Phase Options", "--reset-phases-zero"),
]

CONCISE_HELP_COMMANDS = [
    [],
    ["list"],
    ["filter"],
    ["list", "genes"],
    ["list", "transcripts"],
    ["merge"],
    ["motifs"],
    ["overlap"],
    ["peaks"],
    ["prune"],
    ["summary-genome"],
    ["symbols"],
]


def test_no_args_displays_basic_help_for_all_commands():
    """Running any command with no parameters should print its basic help automatically."""
    all_cmds = [cmd for cmd, _, _ in PROGRESSIVE_HELP_COMMANDS] + CONCISE_HELP_COMMANDS
    for cmd in all_cmds:
        res_no_args = runner.invoke(app, cmd)
        res_help = runner.invoke(app, cmd + ["--help"])
        assert res_help.exit_code == 0, f"{cmd} --help failed: {res_help.output}"
        assert res_no_args.output.strip() == res_help.output.strip(), (
            f"No-args output differed from --help for {cmd}"
        )


def test_progressive_help_hides_advanced_panels_and_expands_on_full_help():
    """Long CLIs show core panels on --help and all panels on --full-help."""
    for cmd, hidden_panel, hidden_flag in PROGRESSIVE_HELP_COMMANDS:
        res_basic = runner.invoke(app, cmd + ["--help"])
        res_full = runner.invoke(app, cmd + ["--full-help"])

        assert res_basic.exit_code == 0
        assert res_full.exit_code == 0
        assert "--full-help" in res_basic.stdout
        basic_flat = " ".join(res_basic.stdout.split())
        assert "Additional option panels hidden for brevity" in basic_flat
        assert hidden_panel in basic_flat  # listed in epilog summary
        assert f"─ {hidden_panel} ─" not in res_basic.stdout  # not rendered as a panel
        assert hidden_flag not in res_basic.stdout

        assert f"─ {hidden_panel} ─" in res_full.stdout
        assert hidden_flag in res_full.stdout
        assert "Additional option panels hidden for brevity" not in " ".join(res_full.stdout.split())


def test_tidy_full_help_preserves_permanently_hidden_flags():
    """Intentionally hidden flags (e.g. --no-clean-features) remain hidden even in --full-help."""
    res_full = runner.invoke(app, ["tidy", "--full-help"])
    assert res_full.exit_code == 0
    # Mentioned in --compatible help text, but never listed as its own option row
    assert "--no-clean-features  " not in res_full.stdout


def test_concise_commands_accept_full_help_as_hidden_alias():
    """Short commands and groups hide --full-help from --help, yet accept it cleanly."""
    for cmd in CONCISE_HELP_COMMANDS:
        res_help = runner.invoke(app, cmd + ["--help"])
        res_full = runner.invoke(app, cmd + ["--full-help"])

        assert res_help.exit_code == 0
        assert res_full.exit_code == 0
        assert "--full-help" not in res_help.stdout
        assert "Additional option panels hidden for brevity" not in res_help.stdout
        assert res_full.stdout == res_help.stdout


def test_standalone_module_app_matches_progressive_help():
    """Per-module standalone Typer apps expose the same progressive help behaviour."""
    from aegis.cli.extract import app as extract_app

    res_no_args = runner.invoke(extract_app, [])
    res_help = runner.invoke(extract_app, ["--help"])
    res_full = runner.invoke(extract_app, ["--full-help"])

    assert res_help.exit_code == 0
    assert res_full.exit_code == 0
    assert res_no_args.output.strip() == res_help.output.strip()
    assert "--infer-missing-cds" not in res_help.stdout
    assert "--infer-missing-cds" in res_full.stdout


def test_cli_subcommands_preserve_utrs_on_export(tmp_path):
    """Ensure rename, symbols, prune, subset, split, merge, and tidy-genome preserve UTRs on export."""
    gff1 = tmp_path / "g1.gff3"
    gff1.write_text(
        "##gff-version 3\n"
        "chr1A\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
        "chr1A\ttest\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1A\ttest\texon\t1\t30\t.\t+\t.\tID=e1;Parent=t1\n"
        "chr1A\ttest\tfive_prime_UTR\t1\t6\t.\t+\t.\tID=u5;Parent=t1\n"
        "chr1A\ttest\tCDS\t7\t24\t.\t+\t0\tID=c1;Parent=t1\n"
        "chr1A\ttest\tthree_prime_UTR\t25\t30\t.\t+\t.\tID=u3;Parent=t1\n"
    )
    gff2 = tmp_path / "g2.gff3"
    gff2.write_text(
        "##gff-version 3\n"
        "chr1A\ttest\tgene\t40\t70\t.\t+\t.\tID=g2\n"
        "chr1A\ttest\tmRNA\t40\t70\t.\t+\t.\tID=t2;Parent=g2\n"
        "chr1A\ttest\texon\t40\t70\t.\t+\t.\tID=e2;Parent=t2\n"
        "chr1A\ttest\tCDS\t46\t63\t.\t+\t0\tID=c2;Parent=t2\n"
    )
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1A\n" + "A" * 100 + "\n")
    sym = tmp_path / "sym.tsv"
    sym.write_text("g1\tMYG1\n")

    cases = [
        (["rename", str(gff1), "-d", str(tmp_path / "ren"), "-o", "out.gff3", "-q"], tmp_path / "ren/out.gff3"),
        (["symbols", str(gff1), str(sym), "-d", str(tmp_path / "sym_gff"), "-o", "out.gff3", "-q"], tmp_path / "sym_gff/out.gff3"),
        (["symbols", str(gff1), str(sym), "--output-format", "gtf", "-d", str(tmp_path / "sym_gtf"), "-o", "out.gtf", "-q"], tmp_path / "sym_gtf/out.gtf"),
        (["prune", str(gff1), "g1", "--keep", "-d", str(tmp_path / "prn"), "-o", "out.gff3", "-q"], tmp_path / "prn/out.gff3"),
        (["subset", str(gff1), "-c", "chr1A", "--no-gene-cap", "-d", str(tmp_path / "sub"), "-oa", "out.gff3", "-q"], tmp_path / "sub/out.gff3"),
        (["split", str(gff1), "-s", "A", "-d", str(tmp_path / "sp_gff"), "-oa", "out_{tag}.gff3", "-q"], tmp_path / "sp_gff/out_A.gff3"),
        (["split", str(gff1), "-s", "A", "-d", str(tmp_path / "sp_gtf"), "-oa", "out_{tag}.gtf", "-q"], tmp_path / "sp_gtf/out_A.gtf"),
        (["merge", str(gff1), str(gff2), "-d", str(tmp_path / "mrg"), "-o", "out.gff3", "-q"], tmp_path / "mrg/out.gff3"),
        (["tidy-genome", str(fa), str(gff1), "-d", str(tmp_path / "tg"), "-oa", "out.gff3", "-q"], tmp_path / "tg/out.gff3"),
    ]
    for args, out_path in cases:
        res = runner.invoke(app, args)
        assert res.exit_code == 0, f"{args[0]} failed: {res.output}"
        content = out_path.read_text()
        assert "five_prime_UTR" in content or "5UTR" in content, f"{args[0]} stripped 5' UTR"
        assert "three_prime_UTR" in content or "3UTR" in content, f"{args[0]} stripped 3' UTR"

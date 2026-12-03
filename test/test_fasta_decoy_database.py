"""FASTA database construction and command-line integration."""
import hashlib
from importlib.resources import files
import subprocess
import sys

from Bio import SeqIO
import pytest
from msptools.FASTA.DecoyDatabase import DecoyDatabase


def test_targets_decoys_and_headers(tmp_path):
    source, output = tmp_path/'input.fa', tmp_path/'output.fasta'
    source.write_text('>sp|P12345|TEST Protein description\nACDEKFGHR*\n>A short\nA\n')
    counts = DecoyDatabase(source, output).build()
    records = list(SeqIO.parse(output, 'fasta'))
    assert [r.id for r in records] == ['sp|P12345|TEST', 'DECOY_sp|P12345|TEST',
                                      'A', 'DECOY_A']
    assert records[1].description == 'DECOY_sp|P12345|TEST Protein description'
    assert str(records[1].seq) == 'RHGFKEDCA*'
    assert counts == {'Targets': 2, 'Contaminants': 0, 'Decoys': 2,
                      'Decoys identical to their target': 1}


@pytest.mark.parametrize('enzyme', [None, 'Trypsin'])
def test_bundled_contaminants_and_cli(tmp_path, enzyme):
    source, output = tmp_path/'input.fa', tmp_path/'output.fa'
    source.write_text('>TEST example\nACDEKFGHR\n')
    command = [
        sys.executable, '-m', 'msptools.cli', 'FASTA', 'CreateDecoyDatabase',
        '--input-path', str(source), '--output-path', str(output),
        '--include-crap', '--decoy-prefix', 'REV_', '--contam-prefix', 'CRAP_']
    if enzyme is not None:
        command.extend(['--enzyme', enzyme])
    result = subprocess.run(command,
        check=True, capture_output=True, text=True)
    records = list(SeqIO.parse(output, 'fasta'))
    assert len(records) == 234
    assert records[2].id == 'CRAP_sp|ALBU_BOVIN|'
    assert records[3].id == 'REV_CRAP_sp|ALBU_BOVIN|'
    assert len({r.id for r in records}) == len(records)
    assert str(records[1].seq) == ('RHGFKEDCA' if enzyme is None else 'EDCAKRHGF')
    assert 'Contaminants: 116' in result.stdout
    assert 'Decoys: 117' in result.stdout
    data = files('msptools.data').joinpath('crap.fasta').read_bytes()
    assert hashlib.sha256(data).hexdigest() == (
        '4b0e6e97ab1d618baa38be612a787d884a781e07f627b919c4b29ac064db5382')


@pytest.mark.parametrize('content', [
    '', 'not FASTA\n', '>\nACDE\n', '>A\n', '>A\nAC-D\n', '>A\nAC*DE\n',
    '>DECOY_A\nACDE\n', '>A\nACDE\n>A\nFGHI\n',
    '>A\nACDE\n>DECOY_A\nFGHI\n',
])
@pytest.mark.parametrize('enzyme', [None, 'Trypsin'])
def test_invalid_inputs_preserve_existing_output(tmp_path, content, enzyme):
    source, output = tmp_path/'input.fa', tmp_path/'output.fa'
    source.write_text(content)
    output.write_text('keep existing output')
    with pytest.raises(ValueError):
        DecoyDatabase(source, output, enzyme=enzyme).build()
    assert output.read_text() == 'keep existing output'
    assert not list(tmp_path.glob('.output.fa.*'))


@pytest.mark.parametrize('options', [
    {'decoy_prefix': ''}, {'contam_prefix': 'BAD PREFIX'},
    {'decoy_prefix': '>'}, {'decoy_prefix': 'CONTAM_'},
    {'contam_prefix': 'DECOY_CONTAM_'}, {'enzyme': ''},
    {'enzyme': 'not_an_enzyme'},
])
def test_invalid_options(tmp_path, options):
    source = tmp_path/'input.fa'
    source.write_text('>A\nACDE\n')
    with pytest.raises(ValueError):
        DecoyDatabase(source, tmp_path/'output.fa', **options).build()


def test_input_output_aliases_rejected(tmp_path):
    source = tmp_path/'input.fa'
    source.write_text('>A\nACDE\n')
    alias = tmp_path/'alias.fa'
    alias.hardlink_to(source)
    for output in (source, alias):
        with pytest.raises(ValueError, match='paths must differ'):
            DecoyDatabase(source, output).build()
    assert source.read_text() == '>A\nACDE\n'


def test_contaminant_accession_collision(tmp_path):
    source = tmp_path/'input.fa'
    source.write_text('>CONTAM_sp|ALBU_BOVIN|\nACDE\n')
    with pytest.raises(ValueError, match='Duplicate output accession'):
        DecoyDatabase(source, tmp_path/'output.fa', include_crap=True).build()
    assert not (tmp_path/'output.fa').exists()


@pytest.mark.parametrize('enzyme, expected', [
    ('Trypsin', 'EDCAKRHGF'), ('no cleavage', 'RHGFKEDCA'),
])
def test_enzyme_changes_peptide_decoy(tmp_path, enzyme, expected):
    source = tmp_path/'input.fa'
    source.write_text('>A\nACDEKFGHR\n')
    output = tmp_path/'output.fa'
    DecoyDatabase(source, output, enzyme=enzyme).build()
    records = list(SeqIO.parse(output, 'fasta'))
    assert str(records[1].seq) == expected


@pytest.mark.parametrize('sequence, expected', [
    ('MACDEKFGHR', 'MRHGFKEDCA'), ('MACDEKFGHR*', 'MRHGFKEDCA*'),
    ('M', 'M'), ('M*', 'M*'), ('ACDEKFGHR', 'RHGFKEDCA'),
])
def test_default_protein_reversal_preserves_initial_m(tmp_path, sequence, expected):
    source, output = tmp_path/'input.fa', tmp_path/'output.fa'
    source.write_text(f'>A\n{sequence}\n')
    DecoyDatabase(source, output).build()
    assert str(list(SeqIO.parse(output, 'fasta'))[1].seq) == expected


def test_cli_defaults_to_protein_mode(tmp_path):
    source, output = tmp_path/'input.fa', tmp_path/'output.fa'
    source.write_text('>A\nMACDEKFGHR\n')
    subprocess.run([
        sys.executable, '-m', 'msptools.cli', 'FASTA', 'CreateDecoyDatabase',
        '--input-path', str(source), '--output-path', str(output)], check=True,
        capture_output=True, text=True)
    assert str(list(SeqIO.parse(output, 'fasta'))[1].seq) == 'MRHGFKEDCA'


@pytest.mark.parametrize('enzyme, decoy', [(None, 'RHGFKEDCA'), ('Trypsin', 'EDCAKRHGF')])
@pytest.mark.parametrize('include_crap', [False, True])
def test_additional_targets_cli(tmp_path, enzyme, decoy, include_crap):
    source, output = tmp_path/'input.fa', tmp_path/'output.fa'
    first, second = tmp_path/'irt.fa', tmp_path/'spike.fa'
    source.write_text('>PRIMARY\nMACDEKFGHR\n')
    first.write_text('>IRT kit standard\nACDEKFGHR\n')
    second.write_text('>SPIKE other standard\nACDEKFGHR\n')
    command = [sys.executable, '-m', 'msptools.cli', 'FASTA', 'CreateDecoyDatabase',
               '--input-path', str(source), '--output-path', str(output),
               '--additional-target-fasta', str(first),
               '--additional-target-fasta', str(second), '--decoy-prefix', 'REV_']
    if enzyme is not None:
        command.extend(['--enzyme', enzyme])
    if include_crap:
        command.append('--include-crap')
    result = subprocess.run(command, check=True, capture_output=True, text=True)
    records = list(SeqIO.parse(output, 'fasta'))
    assert [r.id for r in records[:6]] == [
        'PRIMARY', 'REV_PRIMARY', 'IRT', 'REV_IRT', 'SPIKE', 'REV_SPIKE']
    assert records[2].description == 'IRT kit standard'
    assert records[3].description == 'REV_IRT kit standard'
    assert str(records[2].seq) == str(records[4].seq) == 'ACDEKFGHR'
    assert str(records[3].seq) == str(records[5].seq) == decoy
    assert len(records) == (238 if include_crap else 6)
    assert 'Targets: 3' in result.stdout
    assert f'Decoys: {119 if include_crap else 3}' in result.stdout


@pytest.mark.parametrize('content', [
    '', 'not FASTA\n', '>\nACDE\n', '>IRT\n', '>IRT\nAC-D\n',
    '>DECOY_IRT\nACDE\n', '>PRIMARY\nACDE\n',
    '>IRT\nACDE\n>IRT\nFGHI\n',
    '>CONTAM_sp|ALBU_BOVIN|\nACDE\n',
])
def test_invalid_supplement_preserves_output(tmp_path, content):
    source, supplement, output = tmp_path/'input.fa', tmp_path/'extra.fa', tmp_path/'output.fa'
    source.write_text('>PRIMARY\nACDE\n')
    supplement.write_text(content)
    output.write_text('keep existing output')
    with pytest.raises(ValueError):
        DecoyDatabase(source, output, include_crap=True,
                      additional_target_fastas=[supplement]).build()
    assert output.read_text() == 'keep existing output'
    assert supplement.read_text() == content
    assert not list(tmp_path.glob('.output.fa.*'))


def test_duplicate_accessions_between_supplements(tmp_path):
    source, output = tmp_path/'input.fa', tmp_path/'output.fa'
    first, second = tmp_path/'first.fa', tmp_path/'second.fa'
    source.write_text('>PRIMARY\nACDE\n')
    first.write_text('>IRT first\nACDE\n')
    second.write_text('>IRT second\nFGHI\n')
    with pytest.raises(ValueError, match='Duplicate output accession: IRT'):
        DecoyDatabase(source, output, additional_target_fastas=[first, second]).build()
    assert not output.exists()


def test_output_cannot_alias_supplement(tmp_path):
    source, supplement, alias = tmp_path/'input.fa', tmp_path/'extra.fa', tmp_path/'alias.fa'
    source.write_text('>PRIMARY\nACDE\n')
    supplement.write_text('>IRT\nFGHI\n')
    alias.hardlink_to(supplement)
    for output in (supplement, alias):
        with pytest.raises(ValueError, match='paths must differ'):
            DecoyDatabase(source, output, additional_target_fastas=[supplement]).build()
    assert supplement.read_text() == '>IRT\nFGHI\n'


def test_missing_supplement_preserves_output(tmp_path):
    source, output = tmp_path/'input.fa', tmp_path/'output.fa'
    source.write_text('>PRIMARY\nACDE\n')
    output.write_text('keep existing output')
    with pytest.raises(FileNotFoundError):
        DecoyDatabase(source, output,
                      additional_target_fastas=[tmp_path/'missing.fa']).build()
    assert output.read_text() == 'keep existing output'
    assert not list(tmp_path.glob('.output.fa.*'))

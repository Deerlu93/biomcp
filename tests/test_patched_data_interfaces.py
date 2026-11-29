"""Source fixtures assert identity, values, pagination and read-only MCP contracts."""
import gzip
import json
import os
import select
import subprocess
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import pytest

pytestmark = pytest.mark.needs_binary
root = Path(__file__).resolve().parents[1]
binary = Path(os.environ.get('BIOMCP_BIN', root / 'target/debug/biomcp'))


@pytest.fixture
def provider(tmp_path):
    requests = []
    routes = {}

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            parts = urlsplit(self.path)
            query = parse_qs(parts.query)
            requests.append((parts.path, query))
            result = routes.get(parts.path)
            if callable(result):
                result = result(query)
            if result is None:
                self.send_response(404)
                self.end_headers()
                return
            if isinstance(result, bytes):
                body, content_type = result, 'application/octet-stream'
            elif isinstance(result, str):
                body, content_type = result.encode(), 'application/xml'
            else:
                body, content_type = json.dumps(result).encode(), 'application/json'
            self.send_response(200)
            self.send_header('Content-Type', content_type)
            self.send_header('Content-Length', str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *args):
            pass

    server = ThreadingHTTPServer(('127.0.0.1', 0), Handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    env = dict(os.environ)
    address = f'http://127.0.0.1:{server.server_port}'
    for source in ['ALPHAFOLD', 'HPA', 'GTEX', 'PRIDE', 'OLS4', 'PANGLAODB', 'REACTOME', 'UNIPROT']:
        env[f'BIOMCP_{source}_BASE'] = address
    env.update(BIOMCP_CACHE_MODE='off', BIOMCP_PANGLAODB_DATA_DIR=str(tmp_path / 'markers'), BIOMCP_DATABASE_STATE_DIR=str(tmp_path / 'database'))

    def run(*args, success=True):
        result = subprocess.run([str(binary), '--json', *args], env=env, capture_output=True, text=True, timeout=25)
        if success:
            assert result.returncode == 0, result.stderr + result.stdout
        return result, json.loads(result.stdout)

    yield routes, requests, run, env
    server.shutdown()
    server.server_close()
    thread.join(timeout=2)


def test_alphafold_exact_accession_and_isoform(provider):
    routes, requests, run, _ = provider
    models = [dict(uniprotAccession='P04637-9', entryId='AF-P04637-9-F1', latestVersion=6), dict(uniprotAccession='P04637', entryId='AF-P04637-F1', latestVersion=6)]
    routes['/api/prediction/P04637'] = models
    routes['/api/prediction/P04637-9'] = models
    _, canonical = run('get', 'protein', 'P04637', 'alphafold')
    _, isoform = run('get', 'protein', 'P04637-9', 'alphafold')
    assert [r['entryId'] for r in canonical['alphafold']['models']] == ['AF-P04637-F1']
    assert [r['entryId'] for r in isoform['alphafold']['models']] == ['AF-P04637-9-F1']
    assert all(path.startswith('/api/prediction/') for path, _ in requests), 'AlphaFold depends on an unrelated UniProt request'


def test_gtex_latest_dataset_and_annotation_match(provider):
    routes, requests, run, _ = provider
    routes['/api/v2/metadata/dataset'] = [{'datasetId': 'gtex_v8', 'gencodeVersion': 'v26'}, {'datasetId': 'gtex_v11', 'gencodeVersion': 'v47'}]
    routes['/api/v2/reference/geneSearch'] = {'data': [{'gencodeId': 'ENSG00000141510.19'}]}
    routes['/api/v2/expression/medianGeneExpression'] = {'data': [{'gencodeId': 'ENSG00000141510.19', 'median': 15.8047, 'unit': 'TPM', 'datasetId': 'gtex_v11', 'tissueSiteDetailId': 'Adipose_Subcutaneous'}]}
    _, data = run('get', 'gtex', 'ENSG00000141510', '--limit', '100')
    assert data['dataset']['datasetId'] == 'gtex_v11'
    assert data['results'][0]['median'] == 15.8047
    assert next(q for p, q in requests if p.endswith('/geneSearch'))['gencodeVersion'] == ['v47']
    assert next(q for p, q in requests if p.endswith('/medianGeneExpression'))['datasetId'] == ['gtex_v11']


def test_gtex_rejects_unrelated_gene(provider):
    routes, requests, run, _ = provider
    routes['/api/v2/metadata/dataset'] = [{'datasetId': 'gtex_v11', 'gencodeVersion': 'v47'}]
    routes['/api/v2/reference/geneSearch'] = {'data': [{'gencodeId': 'ENSG99999999999.1'}]}
    result, _ = run('get', 'gtex', 'ENSG00000141510', success=False)
    assert result.returncode != 0
    assert not any(p.endswith('/medianGeneExpression') for p, _ in requests)


def test_hpa_images_and_ms_preserve_context_and_units(provider):
    routes, _, run, _ = provider
    routes['/ENSG00000141510.xml'] = '''<proteinAtlas xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:schemaLocation="https://v26.proteinatlas.org/download/proteinatlas.xsd" schemaVersion="3.2"><entry><antibody id="HPA000001"><tissueExpression technology="IHC"><data><tissue>Liver</tissue><image><imageUrl>https://images.proteinatlas.org/example.jpg</imageUrl></image></data></tissueExpression></antibody><proteinAbundance source="MannLab" technology="MS" assayType="dvpTissue"><data><tissue>Liver</tissue><level unit="Intensity">123.4</level></data></proteinAbundance></entry></proteinAtlas>'''
    _, images = run('get', 'hpa', 'ENSG00000141510', 'images')
    assert images['release'] == '26'
    image = images['images']['results'][0]
    assert image['url'] == 'https://images.proteinatlas.org/example.jpg'
    assert any(c['attributes'].get('id') == 'HPA000001' for c in image['context'])
    routes['/about/help/dataaccess'] = '<table><tr><td>Blood MS</td><td>blconcms</td></tr></table>'
    routes['/api/search_download.php'] = [{'Ensembl': 'ENSG00000141510', 'Blood concentration - Conc. blood MS [pg/L]': '12.3'}]
    _, ms = run('get', 'hpa', 'ENSG00000141510', 'ms')
    assert ms['ms_values']['results'][0]['value'] == '12.3'
    assert ms['modules'][0]['technology'] == 'MS'
    level = ms['modules'][0]['rows'][0]['children'][1]
    assert level['attributes']['unit'] == 'Intensity'
    assert level['text'] == '123.4'


def test_hpa_cell_line_values_and_missing_are_distinct(provider):
    routes, requests, run, _ = provider
    routes['/api/search_download.php'] = [{'Ensembl': 'ENSG00000141510', 'Cell line RNA - 697 [nTPM]': '167.6', 'Cell line RNA - blank [nTPM]': ''}]
    _, data = run('get', 'hpa', 'ENSG00000141510', 'cell_lines', '--group', 'leukemia')
    rows = {r['cell_line']: r['ntpm'] for r in data['cell_lines']['results']}
    assert rows == {'697': 167.6, 'blank': None}
    assert requests[0][1]['columns'] == ['g,eg,cell_RNA_leukemia']


def test_pride_keyword_and_protein_evidence_are_distinct(provider):
    routes, requests, run, _ = provider
    routes['/search/projects'] = [{'accession': 'PXD000001', 'title': 'Keyword only'}]
    routes['/proteins/P04637/datasets'] = {'total': 1, 'datasets': [{'project': 'PXD000002', 'psm_count': 12}]}
    _, keyword = run('search', 'pride', '--query', 'TP53')
    _, protein = run('search', 'pride', '--protein', 'P04637')
    assert keyword['evidence_kind'] == 'project_keyword_match'
    assert protein['evidence_kind'] == 'protein_evidence'
    assert protein['results'][0]['psm_count'] == 12
    assert protein['pagination']['has_more'] is False
    result, _ = run('search', 'pride', '--protein', 'P04637', '--limit', '10', '--offset', '1', success=False)
    assert result.returncode != 0


def test_cl_identity_version_and_hierarchy(provider):
    routes, _, run, _ = provider
    iri = 'http://purl.obolibrary.org/obo/CL_0001054'
    routes['/api/ontologies/cl/terms'] = {'_embedded': {'terms': [{'iri': iri, 'obo_id': 'CL:0001054', 'label': 'CD14-positive monocyte'}]}}
    routes['/api/ontologies/cl/terms/http%253A%252F%252Fpurl.obolibrary.org%252Fobo%252FCL_0001054/parents'] = {'_embedded': {'terms': [{'obo_id': 'CL:0000576'}]}}
    routes['/api/ontologies/cl'] = {'config': {'version': '2026-11-13'}, 'loaded': '2026-11-27'}
    _, data = run('get', 'cell-type', 'CL:0001054', 'parents')
    assert data['ontology_version'] == '2026-11-13'
    assert data['parents']['_embedded']['terms'][0]['obo_id'] == 'CL:0000576'


def test_marker_species_tokens_and_source_date(provider):
    routes, _, run, _ = provider
    routes['/markers.html'] = '<a href="markers/PanglaoDB_markers_27_Mar_2020.tsv.gz">download</a>'
    rows = 'species\tofficial gene symbol\tcell type\nMm Hs\tCD14\tMonocytes\nMm\tCd14\tMonocytes\n4\tCD14\tUnknown\n'
    routes['/markers/PanglaoDB_markers_27_Mar_2020.tsv.gz'] = gzip.compress(rows.encode())
    _, data = run('search', 'marker', '--gene', 'CD14', '--species', 'human')
    assert len(data['results']) == 1
    assert data['results'][0]['species'] == 'Mm Hs'
    assert data['snapshot']['invalid_species_rows'] == 1
    assert '2020' in data['snapshot']['upstream_file']


def test_failed_refresh_keeps_previous_marker_snapshot(provider):
    routes, _, run, _ = provider
    routes['/markers.html'] = '<a href="markers/PanglaoDB_markers_27_Mar_2020.tsv.gz">download</a>'
    key = '/markers/PanglaoDB_markers_27_Mar_2020.tsv.gz'
    routes[key] = gzip.compress(b'species\tofficial gene symbol\tcell type\nHs\tCD14\tMonocytes\n')
    run('database', 'update', '--source', 'panglaodb')
    routes[key] = b'not gzip'
    result, report = run('database', 'update', '--source', 'panglaodb', success=False)
    assert result.returncode != 0
    assert report['sources'][0]['status'] == 'failed'
    _, query = run('search', 'marker', '--gene', 'CD14')
    assert query['results'][0]['cell type'] == 'Monocytes'


def test_database_dry_run_has_no_side_effects(provider):
    _, requests, run, env = provider
    _, report = run('database', 'update', '--all', '--dry-run')
    assert len(report['sources']) == 16
    assert not Path(env['BIOMCP_DATABASE_STATE_DIR']).exists()
    assert requests == []


def test_mcp_schema_exposes_new_typed_entities(provider):
    _, _, run, _ = provider
    _, catalog = run('mcp', 'tools')
    text = json.dumps(catalog)
    for entity in ['hpa', 'pride', 'marker', 'cell-type', 'gtex']:
        assert entity in text
    assert 'alphafold' in text


def test_hpa_catalog_retains_non_cancerous_cell_lines(provider):
    routes, requests, run, _ = provider
    routes['/about/help/dataaccess'] = '<table><tr><td>Cell line RNA</td><td>cell_RNA_non-cancerous</td></tr></table>'
    routes['/api/search_download.php'] = [{'Ensembl': 'ENSG00000141510', 'Cell line RNA - RPE1 [nTPM]': '1.2'}]
    _, data = run('get', 'hpa', 'ENSG00000141510', 'cell_lines')
    assert data['cell_lines']['results'][0]['cell_line'] == 'RPE1'
    assert next(q for path, q in requests if path.endswith('search_download.php'))['columns'] == ['g,eg,cell_RNA_non-cancerous']


def test_alphafold_filters_isoforms_before_pagination(provider):
    routes, _, run, _ = provider
    routes['/api/prediction/P04637'] = [
        {'uniprotAccession': 'P04637-9', 'entryId': 'isoform'},
        {'uniprotAccession': 'P04637', 'entryId': 'fragment1'},
        {'uniprotAccession': 'P04637', 'entryId': 'fragment2'},
    ]
    _, value = run('get', 'protein', 'P04637', 'alphafold', '--limit', '1', '--offset', '1')
    assert [r['entryId'] for r in value['alphafold']['models']] == ['fragment2']
    assert value['alphafold']['pagination']['total'] == 2


def test_pdb_pagination_does_not_include_alphafold_cross_references(provider):
    routes, _, run, _ = provider
    routes['/uniprotkb/P04637.json'] = {'primaryAccession': 'P04637', 'uniProtKBCrossReferences': [
        {'database': 'PDB', 'id': '1TUP'},
        {'database': 'AlphaFoldDB', 'id': 'P04637'},
        {'database': 'PDB', 'id': '2OCJ'},
    ]}
    _, value = run('get', 'protein', 'P04637', 'pdb', '--limit', '1', '--offset', '1')
    assert [r['id'] for r in value['pdb']['results']] == ['2OCJ']
    assert value['pdb']['pagination']['total'] == 2


def test_mcp_wire_queries_and_mutation_rejection(provider):
    routes, _, _, env = provider
    routes['/api/prediction/P04637'] = [{'uniprotAccession': 'P04637', 'entryId': 'AF-P04637-F1'}]
    routes['/api/v2/metadata/dataset'] = [{'datasetId': 'gtex_v11', 'gencodeVersion': 'v47'}]
    routes['/api/v2/reference/geneSearch'] = {'data': [{'gencodeId': 'ENSG00000141510.19'}]}
    routes['/api/v2/expression/medianGeneExpression'] = {'data': [{'median': 15.8}]}
    routes['/about/help/dataaccess'] = '<table><tr><td>Gene</td><td>g</td></tr></table>'
    routes['/proteins/P04637/datasets'] = {'datasets': [{'accession': 'PXD000001'}], 'total': 1}
    routes['/markers.html'] = '<a href="markers/PanglaoDB_markers_27_Mar_2020.tsv.gz">download</a>'
    routes['/markers/PanglaoDB_markers_27_Mar_2020.tsv.gz'] = gzip.compress(b'species\tofficial gene symbol\tcell type\nHs\tCD14\tMonocytes\n')
    routes['/api/ontologies/cl/terms'] = {'_embedded': {'terms': [{'iri': 'http://purl.obolibrary.org/obo/CL_0001054', 'obo_id': 'CL:0001054'}]}}
    routes['/api/ontologies/cl'] = {'config': {'version': '2026-11-13'}}
    process = subprocess.Popen([str(binary), 'serve'], env=env, stdin=subprocess.PIPE,
                               stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, bufsize=1)
    request_id = 0

    def call(method, params):
        nonlocal request_id
        request_id += 1
        process.stdin.write(json.dumps({'jsonrpc': '2.0', 'id': request_id, 'method': method, 'params': params}) + '\n')
        process.stdin.flush()
        assert select.select([process.stdout], [], [], 20)[0], f'MCP timed out: {method}'
        result = json.loads(process.stdout.readline())
        assert result.get('id') == request_id
        assert 'error' not in result, result
        return result['result']

    def query(name, arguments):
        result = call('tools/call', {'name': name, 'arguments': dict(arguments, json=True)})
        assert not result.get('isError'), result
        return json.loads(result['content'][0]['text'])

    try:
        call('initialize', {'protocolVersion': '2025-11-25', 'capabilities': {},
                            'clientInfo': {'name': 'patch-regression', 'version': '1'}})
        process.stdin.write(json.dumps({'jsonrpc': '2.0', 'method': 'notifications/initialized'}) + '\n')
        process.stdin.flush()
        catalog = call('tools/list', {})
        assert len(catalog['tools']) == 7
        alpha = query('get', {'entity': 'protein', 'id': 'P04637', 'sections': ['alphafold']})
        assert alpha['alphafold']['models'][0]['entryId'] == 'AF-P04637-F1'
        gtex = query('get', {'entity': 'gtex', 'id': 'ENSG00000141510', 'limit': 1})
        assert gtex['dataset']['datasetId'] == 'gtex_v11'
        hpa = query('get', {'entity': 'hpa', 'id': 'catalog'})
        assert hpa['fields']['g'] == ['Gene']
        pride = query('search', {'entity': 'pride', 'protein': 'P04637', 'limit': 1})
        assert pride['evidence_kind'] == 'protein_evidence'
        markers = query('search', {'entity': 'marker', 'gene': 'CD14', 'species': 'human', 'limit': 1})
        assert markers['results'][0]['official gene symbol'] == 'CD14'
        cell_type = query('get', {'entity': 'cell-type', 'id': 'CL:0001054'})
        assert cell_type['ontology_version'] == '2026-11-13'
        for command in ['database update --all', 'download --source alphafold --id P04637 --out denied.cif']:
            rejected = call('tools/call', {'name': 'biomcp', 'arguments': {'command': command}})
            assert rejected.get('isError'), rejected
            assert 'read-only' in rejected['content'][0]['text']
        assert not Path(env['BIOMCP_DATABASE_STATE_DIR']).exists()
    finally:
        process.terminate()
        process.communicate(timeout=5)


def test_hpa_release_excludes_sentence_punctuation(provider):
    routes, _, run, _ = provider
    routes['/about/download'] = '<p>Human Protein Atlas version 26.0.</p>'
    routes['/about/help/dataaccess'] = '<table><tr><td>Gene</td><td>g</td></tr></table>'
    _, report = run('database', 'update', '--source', 'hpa')
    assert report['sources'][0]['details']['release'] == '26.0'


def test_disabled_marker_does_not_read_a_cached_snapshot(provider):
    routes, requests, run, _ = provider
    routes['/markers.html'] = '<a href="markers/PanglaoDB_markers_27_Mar_2020.tsv.gz">download</a>'
    routes['/markers/PanglaoDB_markers_27_Mar_2020.tsv.gz'] = gzip.compress(b'species\tofficial gene symbol\tcell type\nHs\tCD14\tMonocytes\n')
    run('search', 'marker', '--gene', 'CD14')
    requests.clear()
    result, value = run('--disable-sources', 'panglaodb', 'search', 'marker', '--gene', 'CD14', success=False)
    assert result.returncode != 0
    assert 'disabled' in json.dumps(value)
    assert requests == []

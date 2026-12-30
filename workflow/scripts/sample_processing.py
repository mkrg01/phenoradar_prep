"""Sample-level generating conditions and a publication-friendly processing table."""
import copy
from pathlib import Path

from common import write_tsv
from read_processing import EM_FIELDS, INPUT_FIELDS, check_read_inputs, summary as read_summary


FIELDS = ['sample_id', 'scientific_name', 'run_accession', 'mintx_version',
          'assembly_method', 'read_acquisition_method', 'fastp_applied', 'marker_lineage', 'completeness_percent',
          'phenoradar_prep_version', 'orthodb_release', 'orthodb_clade', *EM_FIELDS, *INPUT_FIELDS]
PRODUCT_KEYS = ('reference', 'busco', 'quant')


def software_version(root):
    path = Path(root) / 'VERSION'
    return path.read_text().strip() if path.is_file() else 'unknown'


def scientific_conditions(cfg):
    m = cfg.get('mintx')
    if not m:
        return None
    return {'engine': 'mintx', 'version': m['version'], 'grouping': 'standard',
            'selection': 'standard', 'tpm': 'group', 'max_reads': m.get('max_reads'),
            'translation': cfg['translation'], 'orf': 'cdskit-0.27.0-longestorf',
            'lineage': cfg['busco']['lineage'], 'lineage_digest': cfg['busco'].get('source_sha256')}


def generating_conditions(manifest):
    cfg = manifest['config']
    return {'mintx_version': cfg['mintx']['version'], 'assembly_method': 'MinTx',
            'marker_sha256': (manifest.get('busco_reference') or {}).get('sha256'),
            'compatibility': scientific_conditions(cfg)}


def producer(processing):
    """Read observations do not change the identity of the generating software."""
    return ({k: v for k, v in processing.items() if k != 'read_processing'}
            if processing is not None else None)


def with_read_processing(processing, products):
    result = copy.deepcopy(producer(processing))
    if result is None:
        return None
    # Imported complete samples carry both stages on every receipt. Select
    # only the stage actually produced by each product, including on retries.
    reads = {}
    for key, stage in (('reference', 'assembly'), ('quant', 'quant')):
        recorded = (products.get(key) or {}).get('provenance', {}).get('processing') or {}
        if stage == 'quant':
            check_read_inputs({'read_processing': reads}, recorded)
        value = recorded.get('read_processing', {}).get(stage)
        if value is not None:
            reads[stage] = copy.deepcopy(value)
    if reads:
        result['read_processing'] = reads
    return result


def native_processing(products, manifest=None):
    """Never infer a generating release from the configuration of a reuse build."""
    present = [products[key] for key in PRODUCT_KEYS if products.get(key)]
    recorded = [p.get('provenance', {}).get('processing') for p in present]
    if recorded and all(recorded):
        producers = [producer(value) for value in recorded]
        if any(value != producers[0] for value in producers[1:]):
            raise ValueError('sample contains different MinTx generating conditions; rebuild the sample')
        return with_read_processing(recorded[0], products)
    return None


def completed_processing(product, source_config=None):
    return copy.deepcopy(product.get('processing'))


def write_summary(path, data):
    rows = []
    for name, product in sorted(data['products'].items()):
        processing = product.get('processing') or {}
        counts = product['counts']
        total = counts['busco_cds_total']
        complete = counts['busco_cds_single'] + counts['busco_cds_duplicated']
        node = data['odb']['node']
        rows.append({'sample_id': name, 'scientific_name': product['row']['scientific_name'],
                     'run_accession': product['row']['run'],
                     'mintx_version': processing.get('mintx_version', 'unknown'),
                     'assembly_method': processing.get('assembly_method', 'unknown'),
                     **read_summary(processing),
                     'marker_lineage': data['lineage'],
                     'completeness_percent': f'{100 * complete / total:.2f}' if total else 'unknown',
                     'phenoradar_prep_version': product.get('phenoradar_prep_version', 'unknown'),
                     'orthodb_release': data['odb']['version'],
                     'orthodb_clade': {3193: 'Embryophyta', 33090: 'Viridiplantae'}.get(
                         node, f'NCBI Taxonomy ID {node}')})
    write_tsv(path, FIELDS, rows)

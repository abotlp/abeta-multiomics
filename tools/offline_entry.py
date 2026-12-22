"""Execute a historical pipeline stage with Python network operations blocked."""
from pathlib import Path
import csv
import importlib.util
import json
import os
import runpy
import sys


def deny_network(event, args):
    if event in {'socket.__new__', 'urllib.Request', 'http.client.connect', 'socket.connect',
                 'socket.getaddrinfo', 'socket.gethostbyname',
                 'socket.gethostbyaddr', 'socket.sendto'}:
        log = os.environ.get('ABETA_NETWORK_LOG')
        if log:
            with open(log, 'a', encoding='utf-8') as handle:
                handle.write(json.dumps({'event': event}) + '\n')
        raise RuntimeError('Network access disabled: provide the verified local snapshots')


def main():
    sys.addaudithook(deny_network)
    target = sys.argv[1]
    sys.argv = sys.argv[1:]
    if target == '-m':
        module = sys.argv[1]
        sys.argv = sys.argv[1:]
        runpy.run_module(module, run_name='__main__', alter_sys=True)
        return
    path = Path(target).resolve()
    sys.path.insert(0, str(path.parent))
    if path.name == '02_fetch_ensembl_annotations.py' and '--fetch' in sys.argv:
        spec = importlib.util.spec_from_file_location('offline_ensembl', path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        metadata_path = Path('data/external/ensembl/ensembl_reference_metadata.tsv')
        original_metadata = metadata_path.read_bytes()
        metadata = next(csv.DictReader(original_metadata.decode().splitlines(), delimiter='\t'))
        if metadata['release'] != module.ENSEMBL_RELEASE or metadata['release'] != '115':
            raise RuntimeError('Ensembl snapshot release must be 115')
        module.ensembl_release = lambda **kwargs: metadata['release']
        try:
            module.run(module.parse_args())
        finally:
            # Preserve frozen acquisition metadata even when assembly fails.
            metadata_path.write_bytes(original_metadata)
    else:
        runpy.run_path(str(path), run_name='__main__')


if __name__ == '__main__':
    main()

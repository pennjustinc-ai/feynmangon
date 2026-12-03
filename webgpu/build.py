"""Rebuild the tested Phase 12 browser laboratory from pinned upstream fixtures.
No network requests, shader substitution, or GPU fallback. The upstream checkout
is supplied separately by the user; this repository does not vendor its assets.
"""
import argparse
import base64
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPECTED = {
    'engine/runtime/kernels/wgsl/pass_h.wgsl': 'f72e6a4f5b36d02494a30e8b327f592d288334dceaa8096ab1df4ccd2d57399b',
    'engine/runtime/fixtures/geometry/tables_manifest.json': '9a31f019a3086e665df0536d737f3e70b567b80bd52f8f6ee10b514ae901fb8a',
    'engine/runtime/fixtures/geometry/pass_h_tab_th.bin': '80e4dd510417654a99643f5cdd8ef204e35348589a5cb8e7e4f9e5205d74fbe9',
    'engine/runtime/fixtures/geometry/pass_h_tab_psi.bin': '576e1ef4f27828258c4729f9199d26ed0c6e493acc1923dabd4e31810c9dac08',
}
TRACE_SHA256 = 'ff5e8de12af0fbbe820011047570a8581470318b17f2b7e6a00a6139cf27f212'
SHADER_SHA256 = '4444c4a835607025a2546d9b6a882ccff6830834156f2eb3ab4589cc28e71df8'
HTML_SHA256 = 'b40fff87facaa3b8887650f2e8ddecc6d686de3c40b6cde63f507abe08a25e0b'


def checked(path, expected):
    data = path.read_bytes()
    got = hashlib.sha256(data).hexdigest()
    if got != expected:
        raise ValueError(f'SHA-256 mismatch for {path}: {got}')
    return data


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--aquarius', type=Path, required=True, help='Pinned Aquarius checkout root')
    p.add_argument('--trace', type=Path, required=True, help='Generated trace_full directory')
    p.add_argument('--output', type=Path, default=Path('feynmangon_matched_benchmark.html'))
    args = p.parse_args()
    raw = {Path(name).name: checked(args.aquarius / name, sha) for name, sha in EXPECTED.items()}
    full = json.loads(checked(args.trace / 'manifest.json', TRACE_SHA256))
    original = raw['pass_h.wgsl'].decode('utf-8')
    marker = '@compute @workgroup_size(256)\nfn pass_h_encode_main'
    if marker not in original:
        raise ValueError('Expected upstream entry point not found')
    pre = original.split(marker, 1)[0]
    remove = tuple(f'@group(0) @binding({i})' for i in range(4, 9))
    shader = ''.join(line for line in pre.splitlines(keepends=True) if not line.startswith(remove))
    shader += (HERE / 'adapter.wgsl').read_text(encoding='utf-8')
    if hashlib.sha256(shader.encode()).hexdigest() != SHADER_SHA256:
        raise ValueError('Combined shader does not match the tested Phase 12 shader')
    data = {
        'shader': shader,
        'manifest': json.loads(raw['tables_manifest.json'])['pass_h'],
        'th': base64.b64encode(raw['pass_h_tab_th.bin']).decode('ascii'),
        'psi': base64.b64encode(raw['pass_h_tab_psi.bin']).decode('ascii'),
        'full': full,
    }
    html = ((HERE / 'page_prefix.html').read_text(encoding='utf-8')
            + json.dumps(data, separators=(',', ':')) + ';\n'
            + (HERE / 'app.js').read_text(encoding='utf-8') + '</script>')
    out = html.encode('utf-8')
    if hashlib.sha256(out).hexdigest() != HTML_SHA256:
        raise ValueError('Generated HTML does not match the tested Phase 12 laboratory')
    args.output.write_bytes(out)
    print(f'PASS: byte-identical Phase 12 laboratory, SHA-256 {HTML_SHA256}, {len(out)} bytes')


if __name__ == '__main__':
    main()

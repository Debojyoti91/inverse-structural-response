"""Release QA: input hashes, frozen-input hashes, physical exports and data scope."""
from pathlib import Path
from PIL import Image
import csv,json,hashlib,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1];SD=ROOT/'source_data';B=SD/'archive/wu_boxer'
def rd(p):return list(csv.DictReader(p.open()))
checks={}
manifest=rd(SD/'INPUT_MANIFEST_SHA256.csv')
assert all(hashlib.sha256((ROOT/r['packaged_path']).read_bytes()).hexdigest()==r['sha256'] for r in manifest)
checks['input_hashes_verified']=len(manifest)
for folder,name in [(B,'FROZEN_PREDICTIONS'),(B/'second_order','SECOND_ORDER_FROZEN_PREDICTIONS')]:
    assert hashlib.sha256((folder/f'{name}.json').read_bytes()).hexdigest()==(folder/f'{name}.sha256').read_text().split()[0]
    f=json.loads((folder/f'{name}.json').read_text())
    matches=0
    for n,h in f.get('inputs_sha256',{}).items():
        pp=folder/'raw'/n
        assert pp.exists(),pp
        assert hashlib.sha256(pp.read_bytes()).hexdigest()==h,n
        matches+=1
    checks[name+'_frozen_input_hashes']=matches
for ext in ['png','tiff']:
    im=Image.open(ROOT/f'Figure6_ISR_Final.{ext}');assert im.size==(4322,3425)
    dpi=tuple(float(v) for v in im.info['dpi']);assert all(abs(d-600)<.1 for d in dpi)
    checks[ext]=dict(pixels=im.size,dpi=dpi)
svg=ET.parse(ROOT/'Figure6_ISR_Final.svg').getroot();checks['svg_page']=dict(width=svg.attrib['width'],height=svg.attrib['height'])
# XML SVG physical units are points; assert exact 183 × 145 mm vector page.
assert abs(float(svg.attrib['width'].removesuffix('pt'))*25.4/72-183)<1e-5
assert abs(float(svg.attrib['height'].removesuffix('pt'))*25.4/72-145)<1e-5
assert len(rd(SD/'panel_c_all_eight_endpoints.csv'))==8
assert len(rd(SD/'panel_b_both_responses.csv'))==2
assert all(float(r['absolute_relative_error_pct'])>=0 and float(r['lower_2SE_transformed_pct'])>=0 for r in rd(SD/'panel_f_absolute_errors.csv'))
assert all(2.48<=float(r['start'])<float(r['end'])<=2.68 for r in rd(SD/'panel_d_distance_intervals.csv'))
summary=json.loads((SD/'verified_summary.json').read_text());assert summary['MAE_correct_2dp']=='0.21'
checks.update(panel_c_endpoint_count=8,panel_b_response_count=2,MAE_ISR2=summary['metrics']['ISR-2']['MAE'],MAE_display='0.21',distance_intervals_inside_published_domain=True,nonnegative_absolute_errors=True,QC_calculations_performed=0)
(ROOT/'checks/VALIDATION.json').write_text(json.dumps(checks,indent=2))
(ROOT/'checks/VISUAL_QA.md').write_text('''Publication-width visual inspection

Figure page: 183 × 145 mm. Independently rendered the final PDF with macOS PDFKit/Quartz at 200 dpi (1441 × 1142 pixels) and inspected the complete render. The page reports 183.000 × 145.000 mm. Inspected the 600-dpi raster-derived preview as a second comparison.

Verified: asymmetric ~40/60 architecture; original protein plus active-site enlargement; side-by-side negative and positive response renders at equal scale; both parity plots with all eight source records; published versus interpolated distance intervals; dominant dashed-blue/solid-teal analytic line plot with open published diamonds and filled DFT markers and visible uncertainty caps; compact grouped absolute-error bars and uncertainty ranges. All six letters, axes, units, legends and molecular labels are legible at publication width. Removed an initial legend/header overlap in f and inspected the corrected PDF. No remaining clipping or overlaps beyond the intentional near-coincident endpoint markers in c. The column headings and numerical interpretations are omitted from the graphic.

The original molecular render pixel dimensions exceed their displayed 600-dpi requirements. PDF/SVG retain vector axes, lines, markers and text, with embedded original molecular rasters. Raster outputs report 600 dpi and are 4322 × 3425 pixels. Numerical checks and file hashes are in VALIDATION.json and INPUT_MANIFEST_SHA256.csv. No new quantum-chemical calculations were run.
''')
print(json.dumps(checks,indent=2))

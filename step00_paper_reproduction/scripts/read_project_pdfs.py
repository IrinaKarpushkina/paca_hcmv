"""Render the cluster rule PDFs to JPEG pages so they can be read visually, and save the plain
text of the CBIO7102 syllabus to results/metadata/syllabus.txt."""
from pathlib import Path
import pypdfium2 as pdfium
from pypdf import PdfReader
import json

root = Path(__file__).resolve().parents[2]
out = root / 'tmp' / 'pdfs'
out.mkdir(parents=True, exist_ok=True)
for source in sorted((root / 'rules').glob('*.pdf')):
    doc = pdfium.PdfDocument(source)
    for i, page in enumerate(doc):
        image = page.render(scale=1.35).to_pil()
        image.save(out / f'{source.stem}_{i+1:02d}.jpg', quality=90)
    print(f'{source.name}: {len(doc)} pages rendered')
text = '\n\n'.join(f'PAGE {i+1}\n{p.extract_text()}' for i,p in enumerate(PdfReader(root/'CBIO7102.pdf').pages))
(root/'results'/'metadata'/'syllabus.txt').write_text(text, encoding='utf-8')
print('Full syllabus text saved')

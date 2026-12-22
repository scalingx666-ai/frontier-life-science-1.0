"""Download/verify the two raw HCM GWAS summary-statistics files from EBI FTP."""
from __future__ import annotations
import hashlib, re
from common import DATA, get

for study in ['GCST90435255','GCST90435256']:
    folder='GCST90435001-GCST90436000'
    meta=(DATA/f'{study}_meta.yaml').read_text()
    expected=re.search(r'data_file_md5sum:\s*(\w+)',meta).group(1)
    target=DATA/f'{study}.tsv.gz'
    if not target.exists():
        response=get(f'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/{folder}/{study}/{study}.tsv.gz',timeout=600)
        target.write_bytes(response.content)
    actual=hashlib.md5(target.read_bytes()).hexdigest()
    print(study,'bytes',target.stat().st_size,'expected_md5',expected,'actual_md5',actual,'match',actual==expected)
    assert actual==expected

#!/usr/bin/env python3
"""Build the basic-only edition of MoleculeLab from this repository.

Usage:  python tools/make-basic.py <target-folder>

Copies the three basic tools (Molecular Exploration, Molecular Properties,
Reactions & Synthesis) plus My Molecules, About and Terms, with the libraries
they need, into <target-folder>. The Molecular Screening and Functional
Molecules pages are left out, and site.js is patched so the copy always runs
in English, Basic mode, with the mode and language switches hidden.
Files in <target-folder> that are not part of the build (.git, etc.) are kept.
"""
import os, re, shutil, sys

SRC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAGES = ['index.html', 'explorer.html', 'property.html', 'reaction.html', 'draw.js',
         'library.html', 'about.html', 'terms.html']
VENDOR = ['ketcher', 'rdkit', 'openchemlib', '3dmol']

# Source rows kept in the Basic About page (the first cell must start with one of these words)
KEEP_ROWS = ['PubChem', 'PubMed', 'RDKit', '3Dmol', 'Ketcher', 'AqSolDB', 'Klein']
DROP_LI = ['<b>Molecular Screening</b>', '<b>Functional Molecules</b>', '<b>分子筛选</b>', '<b>功能分子</b>',
           'Functional Molecules page', '功能分子页', 'potency values in the design page', 'Potency values in the design page',
           '分子筛选页中的效力', 'Similarity and property filters describe', '相似度和性质筛选描述']

def slim_about(h):
    """Basic About page: only the pages, sources and limits that Basic itself has."""
    # drop the whole "Basic and Professional modes" cards
    h, n = re.subn(r'<div class="card"><h3>(?:Basic and Professional modes|基础模式与专业模式)</h3>.*?</div>\n\n', '', h, flags=re.S)
    assert n == 2, n
    # drop list items about the pages Basic does not have
    out = []
    for line in h.split('\n'):
        if line.startswith('<li>') and any(k in line for k in DROP_LI):
            continue
        if line.startswith('<tr><td>') and not any(re.sub('<[^>]+>', '', line[8:].split('</td>')[0]).startswith(k) for k in KEEP_ROWS):
            continue
        out.append(line)
    h = '\n'.join(out)
    # the databases that only the left-out pages use
    for a, b in [('PubChem, PubMed, Open Targets, ChEMBL', 'PubChem and PubMed'),
                 ('PubChem、PubMed、Open Targets、ChEMBL', 'PubChem 和 PubMed')]:
        assert h.count(a) == 1, a
        h = h.replace(a, b)
    return h

def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    dst = os.path.abspath(sys.argv[1])
    if os.path.abspath(dst) == SRC:
        sys.exit('Target must not be the source repository.')
    os.makedirs(dst, exist_ok=True)
    for p in PAGES:
        shutil.copy2(os.path.join(SRC, p), os.path.join(dst, p))
    for v in VENDOR:
        t = os.path.join(dst, 'vendor', v)
        if os.path.isdir(t):
            shutil.rmtree(t)
        shutil.copytree(os.path.join(SRC, 'vendor', v), t)
    shutil.copy2(os.path.join(SRC, 'LICENCES.md'), os.path.join(dst, 'LICENCES.md'))
    # solubility model files used by Molecular Properties
    os.makedirs(os.path.join(dst, 'models'), exist_ok=True)
    for m in ('solubility-model.json', 'solubility-ad.json'):
        shutil.copy2(os.path.join(SRC, 'models', m), os.path.join(dst, 'models', m))
    # Basic uses the same solubility card as the full site
    p = open(os.path.join(dst, 'property.html'), encoding='utf-8').read()
    o = 'function solCard(){return isPubEd()?solCardOld():solCardRF()}'
    assert p.count(o) == 1
    open(os.path.join(dst, 'property.html'), 'w', encoding='utf-8', newline='\n').write(p.replace(o, 'function solCard(){return solCardRF()}'))
    a = open(os.path.join(dst, 'about.html'), encoding='utf-8').read()
    open(os.path.join(dst, 'about.html'), 'w', encoding='utf-8', newline='\n').write(slim_about(a))
    js = open(os.path.join(SRC, 'site.js'), encoding='utf-8').read()
    # always public edition: ignore ?edition=full, force the flag on
    assert js.count('edition=(public|full)') == 1
    js = js.replace('edition=(public|full)', 'edition=(public)')
    assert js.count("ed = sessionStorage.getItem('ml-ed'); } catch (e) {}") == 1
    js = js.replace("ed = sessionStorage.getItem('ml-ed'); } catch (e) {}",
                    "sessionStorage.setItem('ml-ed', 'public'); ed = 'public'; } catch (e) {}")
    # the Basic site has its own Web3Forms key, so the mailbox shows which site a message came from
    FULL_KEY = '4190ac0a-9450-40f4-ab41-9a8850429659'
    BASIC_KEY = '85ff8d27-5ec9-4075-bcf3-0b63e864d2a2'
    assert js.count(FULL_KEY) == 1 and js.count("subject: 'MoleculeLab feedback'") == 1
    js = js.replace(FULL_KEY, BASIC_KEY).replace("subject: 'MoleculeLab feedback'", "subject: 'MoleculeLab Basic feedback'")
    open(os.path.join(dst, 'site.js'), 'w', encoding='utf-8', newline='\n').write(js)
    print('Built basic edition in', dst)

main()

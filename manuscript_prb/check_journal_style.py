#!/usr/bin/env python3
"""Deterministic APS/PRB copy-editing checks for manuscript_prb."""
from __future__ import annotations
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'manuscript_prb'
checks = []

def add(cid, ok, detail):
    checks.append({'id': cid, 'passed': bool(ok), 'detail': str(detail)})

main = (OUT/'main.tex').read_text()
abstract = main.split(r'\begin{abstract}',1)[1].split(r'\end{abstract}',1)[0]
body_files = [OUT/'main.tex', *sorted((OUT/'sections').glob('*.tex'))]
table_files = sorted((OUT/'tables').glob('*.tex'))
ordered_names = ['introduction.tex','obstructions.tex','constructions.tex','protocol.tex','results.tex','limitations.tex','conclusions.tex','appendix_adjoints.tex','appendix_repro.tex']
body = '\n'.join((OUT/'sections'/name).read_text() for name in ordered_names[:7]) + '\n' + main.split(r'\section*{Data availability}',1)[1] + '\n' + '\n'.join((OUT/'sections'/name).read_text() for name in ordered_names[7:])
prose_no_appendix = '\n'.join((OUT/'sections'/name).read_text() for name in ordered_names[:-1])
all_tex = body + '\n' + '\n'.join(p.read_text() for p in table_files)
builder = (OUT/'build_tables_and_figs.py').read_text()

# (a) Abstract constraints.
plain = re.sub(r'\$[^$]*\$', ' MATH ', abstract)
plain = re.sub(r'\\[A-Za-z]+(?:\[[^]]*\])?(?:\{[^{}]*\})?', ' ', plain)
plain = re.sub(r'[{}\\]', ' ', plain)
wc = len(plain.split())
add('abstract_word_count_le_250', wc <= 250, f'{wc} words')
add('abstract_no_citations', not re.search(r'\\cite\{', abstract), 'no \\cite in Abstract')
add('abstract_no_numbered_crossrefs', not re.search(r'\b(?:Eq|Fig|Table|Sec|Figure|Equation|Section|Reference)\b', abstract), 'no numbered Eq/Fig/Table/Sec/Ref text in Abstract')

# Acronym first-use map. The Abstract is a valid independent first-use location.
ACRONYMS = {
    'KEDF': 'kinetic energy density functional (KEDF)',
    'OF-DFT': 'orbital-free density functional theory (OF-DFT)',
    'KS': 'Kohn--Sham (KS)',
    'DFT': 'density functional theory (DFT)',
    'TF': 'Thomas--Fermi (TF)',
    'vW': 'von Weizsäcker (vW)',
    'UEG': 'uniform electron gas (UEG)',
    'GEA2': 'second-order gradient-expansion approximation (GEA2)',
    'GEA4': 'fourth-order gradient-expansion approximation (GEA4)',
    'GGA': 'generalized-gradient-approximation (GGA)',
    'meta-GGA': 'meta-generalized-gradient-approximation (meta-GGA)',
    'WT': 'Wang--Teter (WT)',
    'MGP': 'Mi--Genova--Pavanello (MGP)',
    'LMGP': 'local-MGP (LMGP)',
    'LKT': 'Luo--Karasiev--Trickey (LKT)',
    'HC': 'Huang--Carter (HC)',
    'BLPS': 'bulk-derived local pseudopotentials (BLPS)',
    'LDA-PZ': 'local-density-approximation Perdew--Zunger (LDA-PZ)',
    'EOS': 'equations of state (EOS)',
    'SCF': 'self-consistent-field (SCF)',
    'BM': 'Birch--Murnaghan (BM)',
    'FD4': 'fourth-order finite-difference (FD4)',
    'PSD': 'positive-semidefinite (PSD)',
    'FFT': 'fast-Fourier-transform (FFT)',
    'RMS': 'root-mean-square (RMS)',
    'FV': 'finite-volume (FV)',
    'CD': 'cubic diamond (CD)',
    'N/A': 'not evaluated by protocol (N/A)',
    'NC': 'nonconverged (NC)',
    'TO': 'timeout (TO)',
    'NPZ': 'NumPy ZIP archive (NPZ)',
    'QE': 'Quantum ESPRESSO (QE)',
    'CSV': 'comma-separated values (CSV)',
    'DOI': 'Digital Object Identifier (DOI)',
    'SHA-256': 'Secure Hash Algorithm 256-bit (SHA-256)',
}
definition_source = abstract + '\n' + body
all_sources = main + '\n' + '\n'.join(p.read_text() for p in body_files[1:] + table_files)
for acr, expansion in ACRONYMS.items():
    match = re.search(re.escape(expansion), definition_source, re.I)
    first_ok = bool(match) and not re.search(
        r'(?<![A-Za-z])' + re.escape(acr) + r'(?![A-Za-z])',
        definition_source[:match.start()] if match else '')
    add(f'acronym_first_use:{acr}', first_ok, expansion)
    definition_count = len(re.findall(re.escape(expansion), all_sources, re.I))
    add(f'acronym_single_definition:{acr}', definition_count == 1,
        f'{definition_count} definitions; exactly one required')
add('abstract_lkt_first_use', 'Luo--Karasiev--Trickey (LKT)' in abstract, 'LKT expanded in Abstract')

smearing_sentence = r'Metallic solids and periodic-array clusters use $0.01$~Ha Fermi--Dirac smearing, whereas diamond Si uses fixed occupations with zero smearing.'
add('smearing_exact_once_protocol',
    (OUT/'sections/protocol.tex').read_text().count(smearing_sentence) == 1,
    'canonical metallic/cluster smearing and diamond-Si fixed-occupation sentence appears once in protocol')
smearing_locations = {
    'main.tex': main,
    'introduction.tex': (OUT/'sections/introduction.tex').read_text(),
    'conclusions.tex': (OUT/'sections/conclusions.tex').read_text(),
    'limitations.tex': (OUT/'sections/limitations.tex').read_text(),
    'tab_phase.tex': (OUT/'tables/tab_phase.tex').read_text(),
}
for name, text in smearing_locations.items():
    add(f'smearing_de_duplicated:{name}', smearing_sentence not in text, 'full canonical sentence not repeated')
add('abstract_smearing_no_overgeneralization',
    'unmatched-temperature internal-energy convention' in abstract and 'finite-smearing references' not in abstract,
    'abstract states the unmatched-temperature convention without overgeneralizing references')
add('abstract_no_undefined_vw_or_rms', r'\TvW' not in abstract and 'RMS-inadequate' not in abstract,
    'no undefined vW macro or RMS shorthand in Abstract')

protocol_text = (OUT/'sections/protocol.tex').read_text()
limitations_text = (OUT/'sections/limitations.tex').read_text()
results_text = (OUT/'sections/results.tex').read_text()
conclusions_text = (OUT/'sections/conclusions.tex').read_text()
obstructions_text = (OUT/'sections/obstructions.tex').read_text()
appendix_repro_text = (OUT/'sections/appendix_repro.tex').read_text()
phase_text = (OUT/'tables/tab_phase.tex').read_text()
cross_text = (OUT/'tables/tab_cross_metric.tex').read_text()
add('notation_initial_definitions',
    '$V_0$ denotes fitted equilibrium volume, $B_0$ bulk modulus, and $E_0$ fitted minimum energy' in protocol_text and
    'let $\\Delta F$ denote a free-energy difference between phases' in protocol_text,
    'V0/B0/E0 and Delta F are defined at first protocol use')
add('abinit_package_name_explicit', 'the ABINIT package' in protocol_text, 'ABINIT identified as a package name')
add('standalone_OF_removed', not re.search(r'(?<![A-Za-z])OF(?![A-Za-z])(?!-DFT)(?!\\text\{-\}DFT)', all_sources),
    'standalone OF removed; OF-DFT used instead')
add('standalone_VM_removed', not re.search(r'(?<![A-Za-z])VM(?![A-Za-z])', all_sources), 'no standalone VM')

TIMING_STATEMENT = 'These are controlled host-specific wall times, not a complexity law or a pure solve-count comparison.'
add('timing_exact_once_protocol', protocol_text.count(TIMING_STATEMENT) == 1,
    f'{protocol_text.count(TIMING_STATEMENT)} occurrences in protocol; expected 1')
for name, text in [('limitations', limitations_text), ('results', results_text),
                   ('tab_eos', (OUT/'tables/tab_eos.tex').read_text())]:
    add(f'timing_de_duplicated:{name}', TIMING_STATEMENT not in text,
        f'{text.count(TIMING_STATEMENT)} full repeats; expected 0')
add('timing_legacy_scope_removed',
    not re.search(r'one-VM|one computer|two-worker|one-shot mean|one-shot wall|one-shot scheduling|one-schedule|ThreadPoolExecutor|jobs=2', all_sources + builder),
    'no concurrent/one-shot timing wording')
timing_summary_path = ROOT/'external_validation_blps/timing_controlled/prb_v1/summary.json'
timing_summary = json.loads(timing_summary_path.read_text()) if timing_summary_path.is_file() else {}
add('controlled_timing_record',
    timing_summary.get('schema') == 'blps-controlled-timing-1.0' and
    timing_summary.get('integration_ready') is True and
    timing_summary.get('scope_coverage') is True and
    timing_summary.get('scope') in ('full', 'scf_complete5') and
    timing_summary.get('dry_run') is False and
    timing_summary.get('synthetic_test_only') is not True and
    timing_summary.get('execution', {}).get('scientific_workers_at_once') == 1 and
    timing_summary.get('execution', {}).get('measured_rounds') == 3 and
    timing_summary.get('execution', {}).get('warmups_per_task') == 1,
    'complete non-dry isolated one-worker three-round timing record')
add('controlled_timing_protocol_details',
    all(token in protocol_text for token in ('one scientific worker process at a time', 'One warm-up',
        'three measured rounds', 'parent wall time', 'median [minimum,maximum]', 'right-censored')),
    'protocol defines scheduling, warm-up, repetitions, wall metric, spread, and censoring')
add('timing_placeholders_resolved', '@@AGG/' not in all_sources and '@@SYS/' not in all_sources,
    'all controlled timing prose placeholders replaced by verified numbers')
add('solver_single_host_scope',
    'one grid and one screening field on a single host' in appendix_repro_text,
    'solver check uses single-host scope without inventing worker parallelism')

add('status_NA_expansion_consistent',
    'not available or not evaluated' not in all_sources and 'not evaluated (N/A)' not in all_sources,
    'N/A is defined once as not evaluated by protocol')
add('status_LMGP_phase_incomplete',
    'LMGP & -- & +80.545 & incomplete & -- & +130.407 & incomplete' in phase_text and
    'Local-MGP is N/A' not in phase_text,
    'failed LMGP phase pairs are incomplete, not N/A')
add('status_LMGP_cross_incomplete',
    'incomplete / incomplete' in cross_text and 'N/A / N/A' not in cross_text,
    'failed LMGP phase signs are incomplete')
add('status_rejected_EOS_excluded',
    'otherwise it is marked excluded' in cross_text and "`not evaluated' is reserved for protocol exclusions" in cross_text,
    'rejected or unsuccessful EOS aggregates use excluded, distinct from protocol exclusion')
add('status_results_semantics',
    'N/A marks protocol exclusion' in results_text and 'timeout (TO)' in results_text and 'nonconverged (NC)' in results_text,
    'Results distinguish protocol exclusion from unfinished/nonconverged runs')
add('status_no_uppercase_walls',
    not re.search(r'\b(?:PASS|FAIL|TIMEOUT)\b', all_sources),
    'no literal PASS/FAIL/TIMEOUT status walls in visible manuscript text')

add('identifier_22Bohr_exact',
    'numeric\\_full\\_field\\_22Bohr\\_additivity\\_failure' in appendix_repro_text and
    '22bohr' not in appendix_repro_text,
    'frozen 22Bohr identifier restored')
add('phase_pair_en_dashes',
    'bcc-fcc' not in all_sources and 'Sn-CD' not in all_sources and
    '\\text{bcc--fcc}' in results_text and '\\text{bcc--fcc}' in phase_text and
    '\\beta\\text{-Sn--CD}' in results_text and '\\beta\\text{-Sn--CD}' in phase_text,
    'bcc--fcc and beta-Sn--CD rendered with text en dashes in Results and phase table')
add('pauli_gradient_notation_unified',
    'vP_{' not in all_sources and '$G_P=' in results_text and
    '$\\overline{G_P}$' in (OUT/'tables/tab_static_summary.tex').read_text() and
    '/ $G_P$' in (OUT/'tables/tab_static_systems.tex').read_text(),
    'G_P used for the Pauli-potential gradient norm; raw key only literal text')
add('unit_spacing_protocol_conversion', '$27211.386245988$~meV/Ha' in protocol_text, 'non-breaking meV/Ha space')
add('unit_spacing_shell_radii', '$r=0.342127$~bohr' in obstructions_text and '$r=0.156047$~bohr' in obstructions_text,
    'non-breaking shell-radius units')
for token in ['$603.564$~meV/atom versus', '$886.466$~meV/atom versus', '$+84.583$~meV/atom',
              '$-747.589$~meV/atom versus', '$169.215$ and $113.309$~meV/atom, respectively']:
    add(f'unit_attachment_results:{token}', token in results_text, token)
add('unit_attachment_eos_status', '1.0~meV/atom' in (OUT/'tables/tab_eos.tex').read_text(), 'RMS threshold carries units')
add('unit_attachment_time_limit', '120~s limit' in (OUT/'tables/tab_failures.tex').read_text(), 'timeout limit carries units')

add('workflow_labels_removed_from_prose',
    not re.search(r'Round-9|development schema|Worker-3|\bW3\b|two-worker', prose_no_appendix),
    'neutral scientific phrasing in main prose')
add('workflow_labels_removed_from_visible_tables',
    not re.search(r'Round-[0-9]+|Worker-[0-9]+|two-worker', '\n'.join(p.read_text() for p in table_files)),
    'no workflow labels in generated tables; verbatim paths remain available in the appendix')
add('figure3_annotation_removed',
    'WT and HC: fit review failed' not in builder and 'Every point is visible' in protocol_text,
    'Figure 3 fit-review status is caption-only, leaving all Si points unobstructed')

# (b) Compound eponyms and ranges must use LaTeX en dashes.
eponyms = ['Thomas-Fermi','Kohn-Sham','Birch-Murnaghan','Huang-Carter','Perdew-Zunger',
           'Levy-Ou-Yang','Kraisler-Schild','Euler-Lagrange','Wang-Teter','Luo-Karasiev-Trickey',
           'Mi-Genova-Pavanello']
for term in eponyms:
    add(f'eponym_en_dash:{term}', term not in all_tex and term not in builder, term)
add('beta_sn_diamond_en_dash', '$\\beta$-Sn-diamond' not in all_tex, 'expected $\\beta$-Sn--diamond')

# (c) Cross-reference casing and non-breaking spaces.
for p in body_files + table_files:
    text = p.read_text()
    for i,line in enumerate(text.splitlines(),1):
        stripped = line.lstrip()
        for full,short in [('Equation','Eq.'),('Figure','Fig.'),('Section','Sec.'),('Reference','Ref.')]:
            if re.search(rf'\b{full}~\\(?:eqref|ref|cite)', stripped):
                is_start = bool(re.search(r'(?:^|[.!?]\s+)(?:\\item\s*)?(?:\\textbf\{[^}]*\}\s*)?'+full+r'~', stripped))
                add(f'crossref_sentence_start:{p.name}:{i}:{full}', is_start, stripped[:180])
            if re.search(rf'\b{short}~\\(?:eqref|ref|cite)', stripped):
                add(f'crossref_mid_short:{p.name}:{i}:{short}', not stripped.startswith(short+'~'), stripped[:180])
        for token in ['Eq.','Fig.','Sec.','Ref.','Table','Appendix']:
            if re.search(re.escape(token)+r'\s+\\(?:eqref|ref|cite)', stripped):
                add(f'crossref_missing_nbspace:{p.name}:{i}:{token}', False, stripped[:180])
add('crossref_table_not_tab', 'Tab.' not in all_tex, 'Table is always spelled out')
add('roman_table_numbers', r'\renewcommand{\thetable}{\Roman{table}}' in main, 'Roman table numbering enabled')

# First citations/inputs in ascending order.
fig_order = ['fig:response','fig:scf','fig:eos','fig:time']
fig_files = re.findall(r'\\includegraphics(?:\[[^]]*\])?\{([^}]+)\}', body)
expected_fig_files = ['fig1_ueg_response.pdf','fig2_scf_metrics.pdf','fig3_eos_curves.pdf','fig4_accuracy_time.pdf']
add('figure_first_citations_ascending', fig_files == expected_fig_files, fig_files)
table_order = ['tab:axiom-exit','tab:response','tab:gate0','tab:static-summary','tab:static-systems','tab:scf-summary',
               'tab:scf-detail-1','tab:scf-detail-2','tab:scf-detail-3','tab:scf-detail-4','tab:scf-detail-5',
               'tab:failures','tab:phase','tab:eos','tab:cross','tab:provenance']
pos = []
for label in table_order:
    target = 'tables/'+label.replace('tab:scf-detail-1','tab_scf_details').replace('tab:scf-detail-2','tab_scf_details').replace('tab:scf-detail-3','tab_scf_details').replace('tab:scf-detail-4','tab_scf_details').replace('tab:scf-detail-5','tab_scf_details') if label.startswith('tab:scf-detail') else 'tables/'+label.replace(':','_').replace('-','_')+'.tex'
    pos.append((label, body.find(target)))
# More robust: compare label-to-file inclusion order directly.
expected_inputs = ['tab_axiom_exit','tab_response','tab_gate0','tab_static_summary','tab_static_systems','tab_scf_summary',
                   'tab_scf_details','tab_scf_details','tab_scf_details','tab_scf_details','tab_scf_details',
                   'tab_failures','tab_phase','tab_eos','tab_cross_metric','tab_provenance']
positions = [(name, body.find('tables/'+name)) for name in expected_inputs]
add('table_inputs_ascending', all(positions[i][1] <= positions[i+1][1] and positions[i][1] >= 0 for i in range(len(positions)-1)), positions)

# (d) Unit consistency and non-breaking spaces.
for p in body_files + table_files:
    text = p.read_text()
    unit_text = text.replace('numeric\\_full\\_field\\_22Bohr\\_additivity\\_failure', 'FROZEN_CHECK_IDENTIFIER')
    for bad in ['Bohr','meV/atomom','Ha/at','bohr$^3$/at']:
        add(f'unit_forbidden:{p.name}:{bad}', not re.search(re.escape(bad)+r'(?!om)', unit_text), bad)
    add(f'unit_meV_at:{p.name}', not re.search(r'meV/at(?!om)', text), 'meV/at is forbidden; use meV/atom')
    for m in re.finditer(r'(?<=\d) (Ha|GPa|meV/atom|bohr|s|K)(?![A-Za-z])', text):
        add(f'unit_nbspace:{p.name}:{m.group(1)}', False, text[max(0,m.start()-30):m.end()+20].replace('\n',' '))
    add(f'unit_no_old_rm:{p.name}', '\\rm ' not in text and '\\rm}' not in text, 'use braced \\mathrm{...}')

# (e) Internal workflow jargon outside the reproducibility appendix.
jargon_patterns = [r'\bRound\s+[0-9]+\b',r'\bGate[- ]?[0-3]\b',r'\bWorker\s+[0-9]+\b',r'\bStage-[12]\b',
                   r'\bsolids_v3\b',r'\bSchema[- ]2\.0\b',r'\bVerifier v[0-9.]+\b',r'\bR[89]\b',r'\bR6\b']
for pattern in jargon_patterns:
    hits = re.findall(pattern, prose_no_appendix)
    add(f'workflow_jargon:{pattern}', not hits, hits)

# (f) Displayed-equation trailing punctuation.
def punctuation_issues(text, name):
    issues=[]
    for env in ['equation','align']:
        for m in re.finditer(r'\\begin\{'+env+r'\}(.*?)\\end\{'+env+r'\}', text, re.S):
            block = m.group(1)
            for lm in re.finditer(r'\\label\{[^}]+\}', block):
                before = block[:lm.start()]
                before = re.sub(r'\\end\{aligned\}', '', before)
                before = re.sub(r'\\qedhere', '', before)
                before = re.sub(r'\\end\{cases\}', '', before)
                before = before.replace('&&','').replace('\\','').strip()
                before = before.rstrip('}').rstrip()
                if before and before[-1] not in '.,;':
                    issues.append((name,lm.group(0),before[-80:].replace('\n',' ')))
    return issues
for p in body_files:
    issues = punctuation_issues(p.read_text(),p.name)
    add(f'display_trailing_punctuation:{p.name}', not issues, issues)

# (g) Bibliography style.
bib = (OUT/'refs.bib').read_text()
for key,journal in {
    'MiReview2023':'Chem. Rev.','LevyOuYang1988':'Phys. Rev. A','Lieb1983':'Int. J. Quantum Chem.',
    'KraislerSchild2020':'Phys. Rev. Research','Kvaal2014':'J. Chem. Phys.','WangTeter1992':'Phys. Rev. B',
    'BlancCances2005':'J. Chem. Phys.','Karasiev2009':'Phys. Rev. B','KarasievTrickey2015':'Adv. Quantum Chem.',
    'LuoLKT2018':'Phys. Rev. B','PerdewConstantin2007':'Phys. Rev. B','Laricchia2014':'J. Chem. Theory Comput.',
    'ConstantinDSLP2025':'J. Chem. Phys.','Sarcinella2021':'Phys. Rev. B','Sarcinella2023':'Int. J. Quantum Chem.',
    'Fabiano2022':'Computation','MiMGP2018':'J. Chem. Phys.','MiLMGP2019':'Phys. Rev. B',
    'HuangCarterBLPS2008':'Phys. Chem. Chem. Phys.','ZhouWangCarter2004':'Phys. Rev. B','HuangCarterHC2010':'Phys. Rev. B',
}.items():
    block_match = re.search(r'@\w+\{'+re.escape(key)+r',.*?(?=\n@|\Z)',bib,re.S)
    block_normalized = block_match.group(0).replace('~', ' ') if block_match else ''
    add(f'bib_journal:{key}', bool(block_match and 'journal = {'+journal+'}' in block_normalized), journal)
blg = OUT/'main.blg'
add('bibtex_no_warnings', blg.exists() and 'Warning--' not in blg.read_text(), blg.read_text() if blg.exists() else 'main.blg missing')
add('frontmatter_author_metadata',
    'Csaba Rosztóczy' in main and '0009-0006-0945-422X' in main and
    'rosztoczy.csaba@gmail.com' in main and 'University of Szeged' in main and
    '[Author names]' not in main and '[Department, Institution, City, Country]' not in main,
    'author, affiliation, ORCID, and corresponding email populated')
add('backmatter_data_availability',
    '\\section*{Data availability}' in main and 'build_tables_and_figs.py' in main and
    'MANUAL_DOI_CHECKLIST.md' in main and 'manually inspected by the author' in main and
    'marked \\textbf{OK}' in main and 'public repository' in main and
    'https://github.com/roszcsab/openmathos-ofdft' in main,
    'Data availability statement with scripts, repository URL, and manual DOI status')
add('backmatter_acknowledgments',
    '\\section*{Acknowledgments}' in main and 'Open Math OS' in main and 'DFTpy 2.2.0' in main and
    '[Acknowledgments to be supplied by the authors.]' not in main,
    'Acknowledgments credit tools/infrastructure and Open Math OS')
add('backmatter_ai_statement',
    '\\section*{AI usage statement}' in main and 'no AI system is an author' in main and
    'human verification' in main,
    'neutral AI usage statement with human-verification boundary')
add('backmatter_changelog',
    '\\section{Change log and remaining blockers}' in main and '5.06\\times10^{-16}' in main and
    'reference_generator_scripts' in main and '11/13' in main,
    'Change log and remaining blockers present')
vsp_q_path = OUT/'checks/vsp_quarantine/quarantine.json'
vsp_q = json.loads(vsp_q_path.read_text()) if vsp_q_path.is_file() else {}
vsp_primary = [OUT/'main.tex', *sorted((OUT/'sections').glob('*.tex')), *sorted((OUT/'tables').glob('*.tex'))]
vsp_unretired = [f'{p.relative_to(ROOT)}:{i}' for p in vsp_primary
                 for i, line in enumerate(p.read_text().splitlines(), 1)
                 if '13/13' in line and 'retired' not in line.lower()]
vsp_failed_ids = {'numeric_full_field_22Bohr_additivity_failure',
                  'numeric_midplane_ell_growth_under_refinement'}
add('vsp_archive_formally_retired',
    vsp_q.get('status') == 'RETIRED_AS_CURRENT_EVIDENCE__VALUES_QUARANTINED' and
    vsp_q.get('archived_13_of_13_valid_current_evidence') is False and
    set(vsp_q.get('failed_check_ids', [])) == vsp_failed_ids and
    all(name.replace('_', r'\_') in appendix_repro_text for name in vsp_failed_ids) and
    '11/13' in main and 'retired' in main.lower() and
    'retired' in appendix_repro_text.lower() and
    r'checks/vsp\_quarantine/' in appendix_repro_text and not vsp_unretired,
    f'archive retirement, exact failed IDs, evidence path, and primary-TeX scan; unretired={vsp_unretired}')
checklist = (OUT/'MANUAL_DOI_CHECKLIST.md').read_text()
add('manual_doi_inspection_recorded',
    '21 Digital Object Identifier (DOI) records' in main and
    'marked \\textbf{OK}' in main and
    'are marked \\textbf{OK}' in appendix_repro_text and
    checklist.count('**OK**') == 21 and '**PENDING HUMAN**' not in checklist,
    'all 21 DOI rows marked OK after manual inspection')
add('generator_archive_recorded',
    'reference_generator_scripts/generate_blps_ks_references.py' in protocol_text and
    'reference_generator_scripts/generate_blps_ks_references.py' in appendix_repro_text and
    'generator_sha256' in builder and 'generator_sha256' in (OUT/'checks/input_integrity.json').read_text(),
    'archived generator source and hash verification recorded')
add('rho0_free_notation',
    'po-free' not in all_sources.lower() and '\\rho_0$-free' in main and
    '\\texorpdfstring{$\\rho_0$}{rho0}-free' in main,
    'consistent $\\rho_0$-free notation; no po-free typo')
add('scaling_error_exponent',
    '5.06\\times10^{-16}' in appendix_repro_text and '5.06e16' not in all_sources and
    '5.06\\times10^{16}' not in all_sources,
    'scaling-error bound is 5.06e-16, not 5.06e16')
proof_failures = []
for p in body_files:
    text = p.read_text()
    for m in re.finditer(r'\\begin\{proof\}(.*?)\\end\{proof\}', text, re.S):
        if '\\qedhere' not in m.group(1):
            proof_failures.append(p.name)
add('proof_markers_consistent', not proof_failures, f'proofs missing qedhere: {proof_failures}')
boxed_missing_punct = []
for p in body_files:
    text = p.read_text()
    for m in re.finditer(r'\\begin\{equation\}(.*?)\\end\{equation\}', text, re.S):
        if '\\boxed{' in m.group(1):
            before_label = m.group(1).split('\\label')[0]
            if not re.search(r'[.,;]\s*(?:\\end\{aligned\})?\}+\s*$', before_label.strip()):
                boxed_missing_punct.append((p.name, before_label[-50:].replace('\n',' ')))
add('box_markers_punctuated', not boxed_missing_punct, boxed_missing_punct)

# Raw control characters, mangled reference prefixes, notation, and table structure.
control_failures = []
for p in body_files + table_files:
    raw = p.read_bytes()
    if any(byte < 32 and byte not in (9, 10) for byte in raw):
        control_failures.append(p.name)
add('no_control_chars_in_tex', not control_failures, control_failures)
add('no_mangled_ref_prefixes',
    re.search(r'(?<![A-Za-z])ef(?:sec|app):', all_sources) is None,
    'no efsec:/efapp: reference leakage')
add('si_beta_sn_standardized',
    '$\\beta$-Sn Si' not in all_sources and 'beta-Sn' not in all_sources and 'B-Sn' not in all_sources,
    'Si beta-Sn notation standardized')
table_issues = []
for p in table_files:
    text = p.read_text()
    if '\\caption{' not in text:
        table_issues.append((p.name, 'missing caption'))
    for m in re.finditer(r'\\begin\{tabular\}\{((?:[^{}]|\{[^{}]*\})*)\}(.*?)\\end\{tabular\}', text, re.S):
        spec = re.sub(r'p\{[^{}]*\}', 'p', m.group(1))
        ncols = len(spec)
        for line in m.group(2).splitlines():
            row = line.strip()
            if not row or row.startswith(('\\toprule', '\\midrule', '\\bottomrule', '\\cmidrule')):
                continue
            amps = len(re.findall(r'(?<!\\)&', row))
            extra = sum(int(x) - 1 for x in re.findall(r'\\multicolumn\{(\d+)\}', row))
            cols = amps + 1 + extra
            if cols != ncols:
                table_issues.append((p.name, row[:90], cols, ncols))
add('table_column_consistency', not table_issues, table_issues[:10])
gate0_text = (OUT/'tables/tab_gate0.tex').read_text()
def gate0_row(label):
    return next((line for line in gate0_text.splitlines() if line.startswith(label + ' &')), '')
for label in ('synth\\_nl\\_a', 'w2', 'w1'):
    add(f'table3_scaling:{label}', '$5.06\\times10^{-16}$' in gate0_row(label), gate0_row(label)[:120])
add('table3_tf_lkt_alignment',
    '0.828401' in gate0_row('TF+vW/9') and '0.436688' in gate0_row('LKT') and
    '0.828401' not in gate0_row('LKT') and '0.436688' not in gate0_row('TF+vW/9'),
    'TF+vW/9 and LKT Lindhard rows aligned')
add('table_notes_refs_clean',
    '\\rho_+' in (OUT/'tables/tab_axiom_exit.tex').read_text() and
    '\\ref{sec:packet-theorem}' in (OUT/'tables/tab_axiom_exit.tex').read_text() and
    '\\ref{app:repro}' in (OUT/'tables/tab_response.tex').read_text(),
    'Table I rho_+ and both cross-references intact')

failures = [c for c in checks if not c['passed']]
result = {'all_passed': not failures, 'check_count': len(checks), 'failures': failures, 'abstract_words': wc,
          'checks': checks}
(OUT/'checks').mkdir(exist_ok=True)
(OUT/'checks/journal_style.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
lines = ['# APS/PRB journal-style report','',f"**{'CLEAN' if not failures else 'DEFECTS_FOUND'}: {len(checks)-len(failures)}/{len(checks)} checks passed.**",'']
if failures:
    lines += ['## Failures',''] + [f"- **{c['id']}** — {c['detail']}" for c in failures]
else:
    lines += ['No style defects found.']
(OUT/'checks/JOURNAL_STYLE.md').write_text('\n'.join(lines)+'\n')
print(json.dumps({'all_passed': not failures, 'check_count': len(checks), 'failure_count': len(failures), 'failures': failures[:30]},indent=2,ensure_ascii=False))
raise SystemExit(1 if failures else 0)

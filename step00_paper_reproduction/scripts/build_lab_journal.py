"""Build a portable notebook from saved scripts and actual terminal logs.

Each registered step yields exactly three cells: command, terminal log, conclusion.
Long repetitive logs are abbreviated explicitly; full logs remain in logs/.
No invented execution counts or Python outputs are attached to unexecuted cells.
"""
from pathlib import Path
import json,re,hashlib

root=Path(__file__).resolve().parents[1]
registry=root/'metadata'/'journal_steps.json'
steps=json.loads(registry.read_text(encoding='utf-8'))
cells=[]
def md(text):return {'cell_type':'markdown','metadata':{},'source':text.splitlines(keepends=True)}
for i,step in enumerate(steps,1):
    command=step['command']
    for script in step.get('scripts',([step['script']] if step.get('script') else [])):
        # a path is either relative to this step (scripts/...) or relative to the repository root,
        # because the step 1 and step 2 stages keep their scripts in their own directories
        path=root/script if (root/script).exists() else root.parent/script
        command+='\n\n# File: '+script+'\n'+path.read_text(encoding='utf-8')
    cells.append(md(f'### {i}. Command: {step["title"]}\n\n```{step.get("language","bash")}\n{command}\n```\n'))
    logs=step.get('logs',([step['log']] if step.get('log') else []))
    if logs:
        raw='\n\n'.join(name+'\n'+(root/name).read_text(encoding='utf-8-sig',errors='replace') for name in logs)
        raw=re.sub(r'\x1b\[[0-9;]*m','',raw)
        lines=raw.splitlines()
        if len(lines)>160 or len(raw)>22000:
            selected=lines[:22]+['',f'... Abbreviated: the full output contains {len(lines)} lines. The complete files are listed below; repeated messages have been omitted.','']+lines[-65:]
            raw='\n'.join(selected)
        log='```text\n'+raw+'\n```\n\nComplete logs: '+', '.join('['+name+']('+name+')' for name in logs)+'.'
    else:
        log=step['summary']+'\n\nThis is a summary of the output that was observed for the preparatory commands; the full output was not saved.'
    cells.append(md('**Terminal log**\n\n'+log+'\n'))
    cells.append(md('**Conclusions**\n\n'+step['conclusion']+'\n'))
notebook={'nbformat':4,'nbformat_minor':5,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},'language_info':{'name':'python'},'title':'CBIO7102: replication of Sayeed, Parameswaran et al.','journal_format':'command — actual terminal log — conclusions; three cells per step'},'cells':cells}
for i,c in enumerate(cells):c['id']=f'journal-{i+1:04d}'
(root/'lab_journal.ipynb').write_text(json.dumps(notebook,ensure_ascii=False,indent=2),encoding='utf-8')
print(f'Journal: {len(steps)} steps, {len(cells)} cells; each step has 3 cells.')

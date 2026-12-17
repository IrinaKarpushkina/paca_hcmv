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
        command+='\n\n# Файл: '+script+'\n'+(root/script).read_text(encoding='utf-8')
    cells.append(md(f'### {i}. Команда: {step["title"]}\n\n```{step.get("language","bash")}\n{command}\n```\n'))
    logs=step.get('logs',([step['log']] if step.get('log') else []))
    if logs:
        raw='\n\n'.join(name+'\n'+(root/name).read_text(encoding='utf-8-sig',errors='replace') for name in logs)
        raw=re.sub(r'\x1b\[[0-9;]*m','',raw)
        lines=raw.splitlines()
        if len(lines)>160 or len(raw)>22000:
            selected=lines[:22]+['',f'... Сокращено: полный вывод содержит {len(lines)} строк. Полные файлы перечислены ниже; повторяющиеся сообщения опущены.','']+lines[-65:]
            raw='\n'.join(selected)
        log='```text\n'+raw+'\n```\n\nПолные журналы: '+', '.join('['+name+']('+name+')' for name in logs)+'.'
    else:
        log=step['summary']+'\n\nЭто сводка наблюдавшегося вывода подготовительных команд; полный вывод не был сохранён.'
    cells.append(md('**Лог из терминала**\n\n'+log+'\n'))
    cells.append(md('**Выводы**\n\n'+step['conclusion']+'\n'))
notebook={'nbformat':4,'nbformat_minor':5,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},'language_info':{'name':'python'},'title':'CBIO7102: репликация Sayeed, Parameswaran et al.','journal_format':'command — actual terminal log — conclusions; three cells per step'},'cells':cells}
for i,c in enumerate(cells):c['id']=f'journal-{i+1:04d}'
(root/'lab_journal.ipynb').write_text(json.dumps(notebook,ensure_ascii=False,indent=2),encoding='utf-8')
print(f'Journal: {len(steps)} steps, {len(cells)} cells; each step has 3 cells.')

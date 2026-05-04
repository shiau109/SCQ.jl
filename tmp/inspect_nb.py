import json
nb=json.load(open(r'd:\github\SCQ.jl\MIST\se_sweep.ipynb',encoding='utf-8'))
for i in [13,14,15]:
    c=nb['cells'][i]
    print('---',i+1,c['cell_type'],c.get('id'))
    print(''.join(c['source']))

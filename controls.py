"""Adverse inputs include valid-looking words and incomplete sets of valid records."""
import json
from pathlib import Path
from verify import block,verify
data=json.loads(Path('words.json').read_text())
rejected=0
for k,records in enumerate(data):
    for bad in ([['010120',1,3]],[['010120',0,4]],[['010120',1,True]],
                [['010120',1,5]],[['010123',1,4]],[['010120',1,4],['212102',1,4]],
                [['012101',1,4]],records[:3]):
        try:block(k,bad)
        except ValueError:rejected+=1
        else:raise AssertionError((k,bad))
for malformed in [data[:5],data+[data[0]],{},[None]*6]:
    try:verify(malformed)
    except ValueError:rejected+=1
    else:raise AssertionError
print('rejected records and files',rejected)

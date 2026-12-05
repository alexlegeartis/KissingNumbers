"""Write the compressed orbit comparison instance."""
import argparse
from pathlib import Path
import numpy as np


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    with np.load(a.input) as z:
        source=z['source']
        assert len(source)
        Q=z['prototype'].astype('i1')
        lengths=z['count'][source[:,2]].astype('i4')
        # Square templates are stored as four successive antipodal tail pairs.
        # The search tests the worst tail sign over each pair.
        code=np.zeros((len(Q),12,32),dtype='i1')
        count=lengths.copy()
        for i,k in enumerate(lengths):
            if k==8:
                code[i,:4,:27]=Q[i,:8:2]
                count[i]=4
            else:
                code[i,:k,:27]=Q[i,:k]
        S=np.pad(z['sign'].astype('i1'),((0,0),(0,5)),constant_values=1)
        sites=source[:,0]*3840+source[:,1]
        with a.output.open('wb') as out:
            for x in (np.array([len(Q),len(S)],dtype='<i4'),count.astype('<i4'),
                      sites.astype('<i4'),z['weight'].astype('<i4'),code,S):
                out.write(x.tobytes())


if __name__=='__main__':
    main()

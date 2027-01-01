from collections import Counter
import itertools
def orbit():
    perms=[[f for f in range(1,16)],[(f*2%16)+(f>>3) for f in range(1,16)],[f^((f&1)<<1) for f in range(1,16)]]
    masks=[sum((f%2)<<(f-1) for f in range(1,16)),0,0]
    allwords=set(range(1<<15))
    while allwords:
        x=min(allwords)
        todo=[x]
        allwords.remove(x)
        for t in todo:
            for g,h in zip(perms,masks):
                y=h^sum(((t>>i)&1)<<(k-1) for i,k in enumerate(g))
                if y in allwords:
                    allwords.remove(y)
                    todo.append(y)
        yield x,len(todo)
def incidence(x):
    return [sum(int(((x>>(f-1))^(f&i).bit_count())&1==0) for f in range(1,16)) for i in range(16)]
if __name__=="__main__":
    for x,n in orbit():print(x,n,sorted(incidence(x)))

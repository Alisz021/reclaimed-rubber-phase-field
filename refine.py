from plane import *
if __name__=='__main__':
 with Pool(2) as pool:
  print(pool.map(solve,[('4-1',33,0,-1,0,r) for r in (60,120)]))

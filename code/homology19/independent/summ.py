import sys
for f in sys.argv[1:]:
    L=[l.split() for l in open(f)]
    print(f, "classes",len(L),"sumweight",sum(int(x[1]) for x in L),"nodes",sum(int(x[2]) for x in L),
          "sols",sum(int(x[3]) for x in L),"weighted",sum(int(x[1])*int(x[3]) for x in L),
          "fixfail",sum(x[4]!='ok' for x in L))

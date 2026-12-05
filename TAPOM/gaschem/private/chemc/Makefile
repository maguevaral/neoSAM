CFLAGS=-O -DWITHWAT -std=gnu89 -fcommon

OBJS=chemc_phorat.o mchemparse.o mchemsyntax.o mcheminp.o

chemc : $(OBJS)
	$(CC) $(OBJS) -lm -o chemc

chemc_phorat.o : chemc_phorat.c mchemparse.h

mchemparse.o : mchemparse.c mchemparse.h

mcheminp.o : mcheminp.c mchemsyntax.h mchemparse.h

mchemsyntax.o : mchemsyntax.c mchemparse.h

mchemsyntax.c mchemsyntax.h : mchemsyntax.y
	bison -y -d mchemsyntax.y
	mv y.tab.c mchemsyntax.c
	mv y.tab.h mchemsyntax.h

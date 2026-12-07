CC=gcc
CFLAGS= -O3 -Wall
LDFLAGS= -O3
#CFLAGS=  -g -O0
#LDFLAGS=  -g

all:  surftri surftri_s 

surftri: surftri.c extend.c
	${CC} -o surftri ${CFLAGS} surftri.c ${LDFLAGS}

surftri_s: surftri.c
	${CC} -o surftri_s ${CFLAGS} -DSPLITTEST surftri.c ${LDFLAGS}

surftri-dist:
	mkdir surftri.989
	cp -aL surftri.c extend.c makefile surftri-guide.txt surftri-counts.txt genus0.alpha genus0m4.alpha genus1.alpha genus-1.alpha genus-2.alpha genus0.holes genus1.holes genus-1.holes genus-2.holes genus0.quad genus0m3.quad genus1.quad genus-1m3.quad  genus-1.quad genus-2.quad surftri.989
	tar -C surftri.989 -zcvf surftri.0.989.tgz .
	rm -R surftri.989

# 4-connected (no separating triangle) triangulations, see ../fourconn/README.md
surftri_4c: surftri.c extend.c plugin_4conn.c
	${CC} -o surftri_4c ${CFLAGS} '-DPLUGIN="plugin_4conn.c"' surftri.c ${LDFLAGS}

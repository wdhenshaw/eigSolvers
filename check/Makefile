#
#  Makefile to run regression tests for genEigs
#
#    make            : build grids (if needed) and run all tests
#    make check-quiet: terse output
#    make replace    : replace all reference check files in results/
#
OGEN = $(Overture)/bin/ogen
SG   = $(Overture)/sampleGrids

check: buildGrids
	@echo "\n ------ RUN genEigs CHECKS ------\n"
	./checkGenEigs.p

check-quiet: buildGrids
	./checkGenEigs.p -verbose=0

replace: buildGrids
	./checkGenEigs.p -replace

# grids used by the regression tests
grids = grids/square32.order2.hdf grids/square32.order4.hdf \
        grids/sice2.order2.hdf grids/sice2.order4.hdf \
        grids/cice2.order2.hdf grids/cice2.order4.hdf \
        grids/box1.order2.hdf

# (ogen may return a non-zero exit status even on success, so check that the grid file exists)
buildGrids: $(grids)

grids/square32.order%.hdf:
	(cd grids && $(OGEN) -noplot $(SG)/squareArg -order=$* -nx=32 > /dev/null); test -f $@
grids/sice2.order%.hdf:
	(cd grids && $(OGEN) -noplot $(SG)/sicArg -order=$* -interp=e -factor=2 > /dev/null); test -f $@
grids/cice2.order%.hdf:
	(cd grids && $(OGEN) -noplot $(SG)/cicArg -order=$* -interp=e -factor=2 > /dev/null); test -f $@
grids/box1.order2.hdf:
	(cd grids && $(OGEN) -noplot $(SG)/boxArg -order=2 -factor=1 > /dev/null); test -f $@

clean:
	rm -f genEigs.check genEigs.cmd genEigsTable.tex genEigs.m grids/ogen.cmd grids/ogen.log grids/ogen.check
	rm -rf debug

.PHONY: check check-quiet replace buildGrids clean

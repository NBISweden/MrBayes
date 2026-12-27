TEST_EXTENSIONS=	.nex .sh

NEX_LOG_DRIVER=	\
	env AM_TAP_AWK='$(AWK)' $(SHELL) \
	$(top_srcdir)/autotools/tap-driver.sh

NEX_LOG_COMPILER=	./runtests.sh

SH_LOG_DRIVER=	$(NEX_LOG_DRIVER)

SH_LOG_COMPILER=	$(SHELL)

# Used by checkpoints.sh, continuous.sh, filenames.sh and seeds.sh
AM_TESTS_ENVIRONMENT=	\
	MB='$(abs_top_builddir)/src/mb$(EXEEXT)'; export MB; \
	TESTS_USE_MPI='$(TESTS_USE_MPI)'; export TESTS_USE_MPI;

TESTS=	checkpoints.sh \
	continuous.sh \
	filenames.sh \
	seeds.sh \
	test1.nex \
	test2.nex \
	test3.nex \
	test4.nex

EXTRA_DIST=	\
	$(TESTS) \
	runtests.sh \
	compare-versions.sh \
	compare

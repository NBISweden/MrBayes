TEST_EXTENSIONS=	.sh

SH_LOG_DRIVER=	\
	env AM_TAP_AWK='$(AWK)' $(SHELL) \
	$(top_srcdir)/autotools/tap-driver.sh

SH_LOG_COMPILER=	$(SHELL)

# Used by functions.sh
AM_TESTS_ENVIRONMENT=	\
	MB='$(abs_top_builddir)/src/mb$(EXEEXT)'; export MB; \
	TESTS_USE_MPI='$(TESTS_USE_MPI)'; export TESTS_USE_MPI;

TESTS=	analyses.sh \
	checkpoints.sh \
	continuous.sh \
	filenames.sh \
	likelihoods.sh \
	lists.sh \
	priors.sh \
	seeds.sh

EXTRA_DIST=	\
	$(TESTS) \
	functions.sh \
	compare-versions.sh \
	compare

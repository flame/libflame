AC_DEFUN([FLA_FIND_BLAS],
[
	AC_REQUIRE([FLA_CHECK_ENABLE_BUILTIN_BLAS])

	if test "$fla_enable_builtin_blas" = "yes" ; then
		AC_MSG_NOTICE([built-in BLAS is enabled; not searching for an external BLAS])
		BLAS_CFLAGS=""
		BLAS_LIBS=""
	else
	fla_blas_found="no"

	dnl Respect explicit BLAS flags when pkg-config is disabled.
	if test "$fla_use_pkg_config" = "no" && test -n "$BLAS_LIBS" ; then
		fla_blas_found="yes"
	fi

	dnl Try pkg-config first, preferring BLIS, then OpenBLAS, then a generic
	dnl BLAS. BLIS is only accepted if it was built with its BLAS compatibility
	dnl layer, which is verified with a link test for dgemm_.
	if test "$fla_use_pkg_config" = "yes" ; then
		PKG_CHECK_MODULES([BLIS], [blis], [
			fla_save_LIBS="$LIBS"
			LIBS="$BLIS_LIBS $LIBS"
			AC_MSG_CHECKING([whether BLIS provides dgemm_])
			AC_LINK_IFELSE([AC_LANG_CALL([], [dgemm_])], [
				AC_MSG_RESULT([yes])
				BLAS_CFLAGS="$BLIS_CFLAGS"
				BLAS_LIBS="$BLIS_LIBS"
				fla_blas_found="yes"
			], [
				AC_MSG_RESULT([no])
			])
			LIBS="$fla_save_LIBS"
		], [:])

		if test "$fla_blas_found" = "no" ; then
			PKG_CHECK_MODULES([OPENBLAS], [openblas], [
				BLAS_CFLAGS="$OPENBLAS_CFLAGS"
				BLAS_LIBS="$OPENBLAS_LIBS"
				fla_blas_found="yes"
			], [:])
		fi

		if test "$fla_blas_found" = "no" ; then
			PKG_CHECK_MODULES([BLAS], [blas], [
				fla_blas_found="yes"
			], [:])
		fi
	fi

	dnl If pkg-config didn't find it, try common library names
	if test "$fla_blas_found" = "no" ; then
		AC_MSG_CHECKING([for BLAS library using standard locations])

		dnl Try linking with common BLAS library names
		AC_SEARCH_LIBS([dgemm_], [openblas blas], [
			BLAS_LIBS="$LIBS"
			AC_MSG_RESULT([found])
			fla_blas_found="yes"
		], [
			AC_MSG_RESULT([not found])
			fla_blas_found="no"
		], [])
	fi

	dnl Try vendor BLAS libraries: BLIS, Intel MKL (LP64 interface, via the
	dnl single dynamic library), IBM ESSL, and Apple Accelerate/vecLib. Each
	dnl candidate is validated with a link test for dgemm_. If MKLROOT is set,
	dnl its library directory is tried for MKL.
	if test "$fla_blas_found" = "no" ; then
		fla_save_LIBS="$LIBS"
		fla_blas_candidates="-lblis"
		if test -n "$MKLROOT" ; then
			fla_blas_candidates="$fla_blas_candidates|-L$MKLROOT/lib/intel64 -lmkl_rt|-L$MKLROOT/lib -lmkl_rt"
		fi
		fla_blas_candidates="$fla_blas_candidates|-lmkl_rt|-lessl|-lessl -lblas|-framework Accelerate|-framework vecLib"

		fla_save_IFS="$IFS"; IFS="|"
		for fla_blas_try in $fla_blas_candidates ; do
			IFS="$fla_save_IFS"
			AC_MSG_CHECKING([for dgemm_ in $fla_blas_try])
			LIBS="$fla_blas_try $fla_save_LIBS"
			AC_LINK_IFELSE([AC_LANG_CALL([], [dgemm_])], [
				AC_MSG_RESULT([yes])
				BLAS_LIBS="$fla_blas_try"
				fla_blas_found="yes"
			], [
				AC_MSG_RESULT([no])
			])
			if test "$fla_blas_found" = "yes" ; then
				break
			fi
			IFS="|"
		done
		IFS="$fla_save_IFS"
		LIBS="$fla_save_LIBS"
	fi

	dnl If still not found, try manual checks
	if test "$fla_blas_found" = "no" ; then
		AC_MSG_WARN([BLAS library not found. Tests will likely fail.])
		BLAS_LIBS=""
	fi
	fi

	AC_SUBST([BLAS_CFLAGS])
	AC_SUBST([BLAS_LIBS])
])

AC_DEFUN([FLA_FIND_LAPACK],
[
	AC_REQUIRE([FLA_CHECK_ENABLE_LAPACK2FLAME])
	AC_REQUIRE([AC_CANONICAL_HOST])

	dnl When lapack2flame is enabled, libflame exports the LAPACK interface
	dnl itself, so an external LAPACK must not be linked into the tests.
	if test "$fla_enable_lapack2flame" = "yes" ; then
		AC_MSG_NOTICE([lapack2flame is enabled; not searching for an external LAPACK])
		LAPACK_CFLAGS=""
		LAPACK_LIBS=""
		fla_lapack_found="no"
	else
	fla_lapack_found="no"
	dnl Respect explicit LAPACK flags when pkg-config is disabled.
	if test "$fla_use_pkg_config" = "no" && test -n "$LAPACK_LIBS" ; then
		fla_lapack_found="yes"
	fi

	dnl Try to detect LAPACK using pkg-config first
	if test "$fla_use_pkg_config" = "yes" ; then
		AC_MSG_CHECKING([for LAPACK library using pkg-config])

		dnl Check for LAPACK via pkg-config
		PKG_CHECK_MODULES([LAPACK], [lapack], [
			LAPACK_CFLAGS="$LAPACK_CFLAGS"
			LAPACK_LIBS="$LAPACK_LIBS"
			AC_MSG_RESULT([found LAPACK])
			fla_lapack_found="yes"
		], [
			AC_MSG_RESULT([not found via pkg-config])
			fla_lapack_found="no"
		])
	fi

	dnl If pkg-config didn't find it, try common library names
	if test "$fla_lapack_found" = "no" ; then
		AC_MSG_CHECKING([for LAPACK library using standard locations])

		dnl Try linking with common LAPACK library names
		dnl We need BLAS linked for this to work, so include BLAS_LIBS. libm is
		dnl a separate library only on Linux.
		case "$host_os" in
			linux*) fla_lapack_libm="-lm" ;;
			*)      fla_lapack_libm="" ;;
		esac
		AC_SEARCH_LIBS([dgesvd_], [lapack], [
			LAPACK_LIBS="$LIBS"
			AC_MSG_RESULT([found])
			fla_lapack_found="yes"
		], [
			AC_MSG_RESULT([not found])
			fla_lapack_found="no"
		], [$BLAS_LIBS $fla_lapack_libm])
	fi

	dnl If still not found, provide a warning but don't fail
	if test "$fla_lapack_found" = "no" ; then
		AC_MSG_WARN([External LAPACK library not found. Tests requiring LAPACK may fail if libflame's LAPACK interfaces are not enabled.])
		LAPACK_LIBS=""
	fi
	fi

	AC_SUBST([LAPACK_CFLAGS])
	AC_SUBST([LAPACK_LIBS])
])

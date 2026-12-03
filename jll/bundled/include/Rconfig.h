/* Rconfig.h for a standalone build of R's nmath (libinlacompatgpl): the
   definitions of the Rconfig.h that R's configure generates and installs
   (here as on macOS arm64; nmath reads only HAVE_VISIBILITY_ATTRIBUTE,
   IEEE_754 and R_INLINE). R-INLA's CI compiles nmath against the installed
   R's headers, which carry these. */
#ifndef R_RCONFIG_H
#define R_RCONFIG_H

#ifndef R_CONFIG_H

#define HAVE_F77_UNDERSCORE 1
#define IEEE_754 1
/* #undef WORDS_BIGENDIAN */
#define R_INLINE inline
#define HAVE_VISIBILITY_ATTRIBUTE 1
#define SUPPORT_UTF8 1
#define SUPPORT_MBCS 1
#define ENABLE_NLS 1
#ifndef DONT_USE_FC_LEN_T
#define FC_LEN_T size_t
#endif
#define SIZEOF_SIZE_T __SIZEOF_SIZE_T__
#define HAVE_UINTPTR_T 1

#endif /* not R_CONFIG_H */

#endif /* not R_RCONFIG_H */

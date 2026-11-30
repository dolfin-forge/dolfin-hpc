#include <dolfin_tests.h>

#ifdef HAVE_CHECK

#include "LinearDistribution/LinearDistribution.h"

//-----------------------------------------------------------------------------
DOLFIN_SUITE_BEGIN( suite, "math" )
{
  DOLFIN_TCASE_CREATE( "LinearDistribution" );
  DOLFIN_TCASE_TIMEOUT( 120 );
  DOLFIN_TCASE_ADD( test_ld_1_1 );
  DOLFIN_TCASE_ADD( test_ld_5_8 );
  DOLFIN_TCASE_ADD( test_ld_1000_7 );
  DOLFIN_TCASE_ADD( test_ld_431985_32 );
  DOLFIN_TCASE_ADD( test_ld_16M_1024 );
  DOLFIN_TCASE_ADD( test_ld_10M_128 );
}
DOLFIN_SUITE_END
//-----------------------------------------------------------------------------
DOLFIN_CHECK_SUITE( "dolfin/math", suite )
//-----------------------------------------------------------------------------

#endif

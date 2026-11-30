#ifdef HAVE_CHECK

#include <vector>
#include <dolfin/math/LinearDistribution.h>

using namespace dolfin;

//-----------------------------------------------------------------------------
// Check owner(i) for index i: owner must equal the unique rank r with
// offset_r <= i < offset_r + size_r.
static void check_index( size_t i, size_t N, size_t P,
                          LinearDistribution const & ld0,
                          std::vector< size_t > const & offsets,
                          std::vector< size_t > const & sizes )
{
  size_t r = ld0.owner( i );
  ck_assert_msg( r < P, "owner out of range" );
  ck_assert_msg( offsets[ r ] <= i && i < offsets[ r ] + sizes[ r ],
                 "owner() does not satisfy offset_r <= i < offset_r+size_r" );
}
//-----------------------------------------------------------------------------
static void check_case( size_t N, size_t P, size_t stride )
{
  // 1. Sizes sum to N
  size_t total = 0;
  for ( size_t r = 0; r < P; ++r )
  {
    LinearDistribution ldr( N, P, r );
    total += ldr.size;
  }
  ck_assert_msg( total == N, "sizes do not sum to N" );

  // owner() uses only L and R, which are global (independent of rank)
  LinearDistribution ld0( N, P, 0 );

  std::vector< size_t > offsets( P ), sizes( P );
  for ( size_t r = 0; r < P; ++r )
  {
    LinearDistribution ldr( N, P, r );
    offsets[ r ] = ldr.offset;
    sizes[ r ]   = ldr.size;
  }

  // 2. Stride pass
  for ( size_t i = 0; i < N; i += stride )
    check_index( i, N, P, ld0, offsets, sizes );

  // 3. Block-boundary pass: for each rank, check the four boundary indices
  for ( size_t r = 0; r < P; ++r )
  {
    size_t off = offsets[ r ], sz = sizes[ r ];
    if ( sz == 0 ) continue;
    if ( off > 0 )       check_index( off - 1, N, P, ld0, offsets, sizes );
                         check_index( off,     N, P, ld0, offsets, sizes );
                         check_index( off + sz - 1, N, P, ld0, offsets, sizes );
    if ( off + sz < N )  check_index( off + sz, N, P, ld0, offsets, sizes );
  }
}
//-----------------------------------------------------------------------------
// (N=1, P=1)
DOLFIN_START_TEST( test_ld_1_1 )
{
  check_case( 1, 1, 1 );
}
DOLFIN_END_TEST
//-----------------------------------------------------------------------------
// (N=5, P=8): L==0 case — global_size < card
DOLFIN_START_TEST( test_ld_5_8 )
{
  check_case( 5, 8, 1 );
}
DOLFIN_END_TEST
//-----------------------------------------------------------------------------
// (N=1000, P=7)
DOLFIN_START_TEST( test_ld_1000_7 )
{
  check_case( 1000, 7, 1 );
}
DOLFIN_END_TEST
//-----------------------------------------------------------------------------
// (N=13499*32+17=431985, P=32)
DOLFIN_START_TEST( test_ld_431985_32 )
{
  check_case( 13499 * 32 + 17, 32, 1 );
}
DOLFIN_END_TEST
//-----------------------------------------------------------------------------
// (N=2^24+3=16777219, P=1024): stride + boundaries
DOLFIN_START_TEST( test_ld_16M_1024 )
{
  check_case( ( size_t( 1 ) << 24 ) + 3, 1024, 10000 );
}
DOLFIN_END_TEST
//-----------------------------------------------------------------------------
// (N=10^7, P=128): stride + boundaries
DOLFIN_START_TEST( test_ld_10M_128 )
{
  check_case( 10000000, 128, 10000 );
}
DOLFIN_END_TEST
//-----------------------------------------------------------------------------

#endif

#include <Rcpp.h>
#include <Rmath.h>
#include <stdio.h>
using namespace Rcpp;

#include "spar_types.h"

#define STR(x)   #x
#define SHOW_DEFINE(x) STR(x)

// Progress printing to stdout is OFF by default: a package should not write to
// the console, and it corrupts non-interactive logs (knitr, R CMD check). Define
// VERBOSE at compile time to restore the per-percent progress + RAM readout.
// #define VERBOSE

// Sparse matrix struct
struct sparMatrix
{
	int nx, ny, nz;     // Data grid size
	int mx, my, mz;     // Block grid size
	int bs, bs2, bs3;   // Block size
	sparType *blockValue;
	sparType **blockData;
	int px, py, pz;     // Periodic boundaries
	sparType def;		// Default value
};

// List element struct
typedef struct sparListItem
{
	int x, y, z;
	struct sparListItem *next;
	//struct sparListItem *prev;
} sparListItem;

// List struct
typedef struct sparList
{
	long size;
	struct sparListItem *first;
	struct sparListItem *last;
} sparList;

// Finalizer for the external pointer. The matrix is allocated with malloc/calloc
// (struct, block table and block payloads), so it must be released with
// sparFreeCpp and not with the default `delete` finalizer, which would free the
// struct only and leak every block.
void sparFreeCpp( sparMatrix *matrix );
inline void sparFinalize( sparMatrix *matrix )
{
	if( matrix != NULL )
	{
		sparFreeCpp(matrix);
	}
}
typedef Rcpp::XPtr< sparMatrix, Rcpp::PreserveStorage, sparFinalize, false > sparXPtr;

// [[Rcpp::export]]
SEXP sparNull()
{
	sparMatrix *matrix;
	matrix = NULL;

	// Wrap the pointer as an external pointer
	sparXPtr pointer(matrix, true);
	return pointer;
}

// [[Rcpp::export]]
SEXP sparInit( int nx, int ny, int nz, int bs, sparType def )
{
	if( nx <= 0 || ny <= 0 || nz <= 0 )
	{
		REprintf("sparInit error: Matrix size must be positive\n");
		return sparNull();
	}

	if( bs <= 0 )
	{
		REprintf("sparInit error: Block size must be positive\n");
		return sparNull();
	}

	sparMatrix *matrix;
	matrix = (sparMatrix*) malloc(sizeof(sparMatrix));

	matrix->nx = nx;
	matrix->ny = ny;
	matrix->nz = nz;

	// Not periodic by default
	matrix->px = 0;
	matrix->py = 0;
	matrix->pz = 0;

	matrix->bs  = bs;
	matrix->bs2 = bs * bs;
	matrix->bs3 = bs * bs * bs;

	// Default value
	matrix->def = def;

	// Block grid size
	matrix->mx = (int)( ( nx + bs - 1 ) / bs );
	matrix->my = (int)( ( ny + bs - 1 ) / bs );
	matrix->mz = (int)( ( nz + bs - 1 ) / bs );

	int n;
	n = matrix->mx * matrix->my * matrix->mz;
	matrix->blockValue = (sparType*) calloc( n, sizeof(sparType) ); // Sets to 0s
	matrix->blockData = (sparType**) calloc( n, sizeof(sparType*) ); // Sets to NULLs

	int i;
	for( i = 0 ; i < n ; i++ )
	{
		matrix->blockData[i] = NULL;
		matrix->blockValue[i] = def;
	}

	// Wrap the pointer as an external pointer
	sparXPtr pointer(matrix, true);
	return pointer;
}

sparMatrix* sparInitCpp( int nx, int ny, int nz, int bs, sparType def )
{
	if( nx <= 0 || ny <= 0 || nz <= 0 )
	{
		REprintf("sparInitCpp error: Matrix size must be positive\n");
		return NULL;
	}

	if( bs <= 0 )
	{
		REprintf("sparInitCpp error: Block size must be positive\n");
		return NULL;
	}

	sparMatrix *matrix;
	matrix = (sparMatrix*) malloc(sizeof(sparMatrix));

	matrix->nx = nx;
	matrix->ny = ny;
	matrix->nz = nz;

	matrix->px = 0;
	matrix->py = 0;
	matrix->pz = 0;

	matrix->bs  = bs;
	matrix->bs2 = bs * bs;
	matrix->bs3 = bs * bs * bs;

	// Default value
	matrix->def = def;

	// Block grid size
	matrix->mx = (int)( ( nx + bs - 1 ) / bs );
	matrix->my = (int)( ( ny + bs - 1 ) / bs );
	matrix->mz = (int)( ( nz + bs - 1 ) / bs );

	int n = matrix->mx * matrix->my * matrix->mz;

	matrix->blockValue = (sparType*) calloc( n, sizeof(sparType) ); // Sets to 0s
	matrix->blockData = (sparType**) calloc( n, sizeof(sparType*) ); // Sets to NULLs

	int i;
	for( i = 0 ; i < n ; i++ )
	{
		matrix->blockData[i] = NULL;
		matrix->blockValue[i] = def;
	}

	return matrix;
}

// [[Rcpp::export]]
void sparFree( SEXP xp )
{
	// Read the address directly: the pointer may already have been cleared
	sparMatrix *matrix = (sparMatrix*) R_ExternalPtrAddr(xp);

	if( matrix == NULL )
	{
		return; // Already freed
	}

	// Clear the external pointer so the finalizer does not free it again
	R_ClearExternalPtr(xp);

	int n;
	n = matrix->mx * matrix->my * matrix->mz;

	int i;
	for( i=0 ; i<n ; i++ )
	{
		if( matrix->blockData[i] != NULL )
		{
			free( matrix->blockData[i] );
		}
	}

	free(matrix->blockData);
	free(matrix->blockValue);
	free(matrix);
}

void sparFreeCpp( sparMatrix *matrix )
{
	if( matrix == NULL )
	{
		REprintf("sparFreeCpp error: NULL instance\n");
		return;
	}

	int n;
	n = matrix->mx * matrix->my * matrix->mz;

	int i;
	for( i=0 ; i<n ; i++ )
	{
		if( matrix->blockData[i] != NULL )
		{
			free( matrix->blockData[i] );
		}
	}

	free(matrix->blockData);
	free(matrix->blockValue);
	free(matrix);
}

// [[Rcpp::export]]
void sparReset( SEXP xp )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparReset error: NULL instance\n");
		return;
	}

	int n;
	n = matrix->mx * matrix->my * matrix->mz;

	int i;
	for( i=0 ; i<n ; i++ )
	{
		if( matrix->blockData[i] != NULL )
		{
			free( matrix->blockData[i] );
			matrix->blockData[i] = NULL;
		}
		matrix->blockValue[i] = matrix->def;
	}
}

// [[Rcpp::export]]
int sparNx( SEXP xp )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparNx error: NULL instance\n");
		return 0;
	}

	return matrix->nx;
}

// [[Rcpp::export]]
int sparNy( SEXP xp )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparNy error: NULL instance\n");
		return 0;
	}

	return matrix->ny;
}

// [[Rcpp::export]]
int sparNz( SEXP xp )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparNz error: NULL instance\n");
		return 0;
	}

	return matrix->nz;
}

// [[Rcpp::export]]
int sparBs( SEXP xp )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparBs error: NULL instance\n");
		return 0;
	}

	return matrix->bs;
}

// [[Rcpp::export]]
void sparSetPeriodic( SEXP xp, IntegerVector vec )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparSetPeriodic error: NULL instance\n");
		return;
	}

	if( vec.size() != 3 )
	{
		REprintf("sparSetPeriodic error: Wrong vector size (%lld)\n", (long long)vec.size());
		return;
	}

	if( vec[0] == 1 )
	{
		matrix->px = 1;
	}
	else if( vec[0] == 0 )
	{
		matrix->px = 0;
	}

	if( vec[1] == 1 )
	{
		matrix->py = 1;
	}
	else if( vec[1] == 0 )
	{
		matrix->py = 0;
	}

	if( vec[2] == 1 )
	{
		matrix->pz = 1;
	}
	else if( vec[2] == 0 )
	{
		matrix->pz = 0;
	}
}

// [[Rcpp::export]]
IntegerVector sparGetPeriodic( SEXP xp )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	IntegerVector out(3);
	if( matrix == NULL )
	{
		REprintf("sparGetPeriodic error: NULL instance\n");
		return out;
	}
	out[0] = matrix->px;
	out[1] = matrix->py;
	out[2] = matrix->pz;
	return out;
}

// [[Rcpp::export]]
double sparMemory( SEXP xp )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparMemory error: NULL instance\n");
		return 0.0;
	}

	double size;
	size = ( (double)(sizeof(sparType)) + (double)(sizeof(sparType*)) ) * (double)(matrix->mx) * (double)(matrix->my) * (double)(matrix->mz);

	int n;
	n = matrix->mx * matrix->my * matrix->mz;

	int i;
	for( i=0 ; i<n ; i++ )
	{
		if( matrix->blockData[i] != NULL )
		{
			size = size + (double)( sizeof(sparType) ) * (double)( matrix->bs3 );
		}
	}

	return size;
}

double sparMemoryCpp( sparMatrix *matrix )
{
	double size;

	size = ( (double)(sizeof(sparType)) + (double)(sizeof(sparType*)) ) * (double)(matrix->mx) * (double)(matrix->my) * (double)(matrix->mz);

	int i, n;

	n = matrix->mx * matrix->my * matrix->mz;

	for( i=0 ; i<n ; i++ )
	{
		if( matrix->blockData[i] != NULL )
		{
			size = size + (double)( sizeof(sparType) ) * (double)( matrix->bs3 );
		}
	}

	return size;
}

void sparSetCpp( sparMatrix *matrix, int x, int y, int z, sparType value )
{
	// This function is unsafe so ensure the call in advance
	//if( x < 0 || y < 0 || z < 0 || x >= matrix->nx || y >= matrix->ny || z >= matrix->nz )
	//{
	//	REprintf("sparSetCpp error: Point out of boundaries\n");
	//	return;
	//}

	int bs, bs3;
	bs = matrix->bs;
	bs3 = matrix->bs3;

	int i1, j1, k1;
	i1 = x / bs;
	j1 = y / bs;
	k1 = z / bs;

	int i2, j2, k2;
	i2 = x % bs;
	j2 = y % bs;
	k2 = z % bs;

	int n;
	n = i1 + matrix->mx * ( j1 + matrix->my * k1 );

	sparType blockValue;
	blockValue = matrix->blockValue[n];

	sparType *blockData;
	blockData = matrix->blockData[n];

	// Homogeneous block
	if( blockData == NULL )
	{
		// If input value is different
		if( value != blockValue )
		{
			// Expand block
			blockData = (sparType*) calloc( bs3, sizeof(sparType) );
			matrix->blockData[n] = blockData;
			// Set previous value
			int i;
			for( i = 0 ; i < bs3 ; i++ )
			{
				blockData[i] = blockValue;
			}
			// Set new value
			blockData[ i2 + bs * ( j2 + bs * k2 ) ] = value;
		}
		//else
		//{
			// Do nothing
		//}
	}
	// Heterogeneous block
	else
	{
		// Set the new value
		blockData[ i2 + bs * ( j2 + bs * k2 ) ] = value;
		// Try to simplify the block
		int nx, ny, nz;
		nx = matrix->nx;
		ny = matrix->ny;
		nz = matrix->nz;
		int allTheSame;
		allTheSame = 1;
		sparType first;
		first = blockData[0];
		int i, j, k;
		for( k = 0 ; k < bs ; k++ )
		{
			if( k1 * bs + k < nz ) // Avoid points from partial blocks
			for( j = 0 ; j < bs ; j++ )
			{
				if( j1 * bs + j < ny ) // Idem
				for( i = 0 ; i < bs ; i++ )
				{
					if( i1 * bs + i < nx ) // Idem
					if( blockData[ i + bs * ( j + bs * k ) ] != first )
					{
						allTheSame = 0;
						i = j = k = bs;
					}
				}
			}
		}
		if( allTheSame )
		{
			matrix->blockValue[n] = first;
			free(matrix->blockData[n]);
			matrix->blockData[n] = NULL;
		}
	}
}

// [[Rcpp::export]]
void sparSetPoint( SEXP xp, sparType data, IntegerVector vec )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparSetPoint error: NULL instance\n");
		return;
	}

	if( vec.size() != 3 )
	{
		REprintf("sparSetPoint error: Wrong vector size (%lld)\n", (long long)vec.size());
		return;
	}

	int i, j, k;
	i = vec[0];
	j = vec[1];
	k = vec[2];

	if( i < 0 || j < 0 || k < 0 || i >= matrix->nx || j >= matrix->ny || k >= matrix->nz )
	{
		REprintf("sparSetPoint error: Point out of boundaries\n");
		return;
	}

	sparSetCpp( matrix, i, j, k, data );
}

// [[Rcpp::export]]
void sparSetBlock( SEXP xp, sparVector data, IntegerVector veci, IntegerVector vecf )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparSetBlock error: NULL instance\n");
		return;
	}

	if( veci.size() != 3 )
	{
		REprintf("sparSetBlock error: Wrong start range size (%lld)\n", (long long)veci.size());
		return;
	}

	if( vecf.size() != 3 )
	{
		REprintf("sparSetBlock error: Wrong end range size (%lld)\n", (long long)vecf.size());
		return;
	}

	int xi, yi, zi;
	int xf, yf, zf;

	xi = veci[0];
	yi = veci[1];
	zi = veci[2];
	xf = vecf[0];
	yf = vecf[1];
	zf = vecf[2];

	if( xi > xf || yi > yf || zi > zf )
	{
		REprintf("sparSetBlock error: End range must be greater than start range\n");
		return;
	}

	if( xi < 0 || yi < 0 || zi < 0 || xi >= matrix->nx || yi >= matrix->ny || zi >= matrix->nz ||
		xf < 0 || yf < 0 || zf < 0 || xf >= matrix->nx || yf >= matrix->ny || zf >= matrix->nz )
	{
		REprintf("sparSetBlock error: Range out of boundaries\n");
		return;
	}

	long n;
	n = (long)( xf - xi + 1 ) * (long)( yf - yi + 1 ) * (long)( zf - zi + 1 );

	if( n != data.size() )
	{
		REprintf("sparSetBlock error: Range and data size doesn't match\n");
		return;
	}

	int i, j, k;
	n = 0;
	for( k=zi ; k<=zf ; k++ )
	{
		for( j=yi ; j<=yf ; j++ )
		{
			for( i=xi ; i<=xf ; i++ )
			{
				sparSetCpp( matrix, i, j, k, data[n] );
				n++;
			}
		}
	}
}

// [[Rcpp::export]]
void sparSet( SEXP xp, sparVector data, IntegerVector vecx, IntegerVector vecy, IntegerVector vecz )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparSet error: NULL instance\n");
		return;
	}

	if( vecx.size() != matrix->nx )
	{
		REprintf("sparSet error: Wrong vector x size (%lld)\n", (long long)vecx.size());
		return;
	}

	if( vecy.size() != matrix->ny )
	{
		REprintf("sparSet error: Wrong vector y size (%lld)\n", (long long)vecy.size());
		return;
	}

	if( vecz.size() != matrix->nz )
	{
		REprintf("sparSet error: Wrong vector z size (%lld)\n", (long long)vecz.size());
		return;
	}

	int nx, ny, nz;
	nx = matrix->nx;
	ny = matrix->ny;
	nz = matrix->nz;

	int i, j, k, n;
	n = 0;
	for( k=0 ; k<nz ; k++ )
	{
		if( vecz[k] == 1 )
		for( j=0 ; j<ny ; j++ )
		{
			if( vecy[j] == 1 )
			for( i=0 ; i<nx ; i++ )
			{
				if( vecx[i] == 1 )
				{
					n++;
				}
			}
		}
	}

	if( n != data.size() )
	{
		REprintf("sparSet error: Range and data size doesn't match\n");
		return;
	}

	n = 0;
	for( k=0 ; k<nz ; k++ )
	{
		if( vecz[k] == 1 )
		for( j=0 ; j<ny ; j++ )
		{
			if( vecy[j] == 1 )
			for( i=0 ; i<nx ; i++ )
			{
				if( vecx[i] == 1 )
				{
					sparSetCpp( matrix, i, j, k, data[n] );
					n++;
				}
			}
		}
	}
}

sparType sparGetCpp( sparMatrix *matrix, int x, int y, int z )
{
	// This function is unsafe so ensure the call in advance

	// Just for debug
	//if( x < 0 || y < 0 || z < 0 || x >= matrix->nx || y >= matrix->ny || z >= matrix->nz )
	//{
	//	REprintf("sparGetCpp error: Point out of boundaries: %d %d %d\n", x, y, z);
	//	return 0;
	//}

	int bs;
	bs = matrix->bs;

	int i1, j1, k1;
	i1 = x / bs;
	j1 = y / bs;
	k1 = z / bs;

	int n;
	n = i1 + matrix->mx * ( j1 + matrix->my * k1 );

	//sparType blockValue;
	//blockValue = matrix->blockValue[n];

	sparType *blockData;
	blockData = matrix->blockData[n];

	// Homogeneous block
	if( blockData == NULL )
	{
		//return blockValue;
		return matrix->blockValue[n];
	}
	// Heterogeneous block
	else
	{
		int i2, j2, k2;
		i2 = x % bs;
		j2 = y % bs;
		k2 = z % bs;
		return blockData[ i2 + bs * ( j2 + bs * k2 ) ];
	}
}

// Same as sparGetCpp but returns 0 instead of ND
sparType sparGet2Cpp( sparMatrix *matrix, int x, int y, int z )
{
	sparType value;
	value = sparGetCpp( matrix, x, y, z );
	if( value > SPAR_NA )
	{
		return value;
	}
	return 0;
}

// [[Rcpp::export]]
sparType sparGetPoint( SEXP xp, IntegerVector vec )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparGetPoint error: NULL instance\n");
		return 0;
	}

	if( vec.size() != 3 )
	{
		REprintf("sparGetPoint error: Wrong vector size (%lld)\n", (long long)vec.size());
		return 0;
	}

	int i, j, k;
	i = vec[0];
	j = vec[1];
	k = vec[2];

	if( i < 0 || j < 0 || k < 0 || i >= matrix->nx || j >= matrix->ny || k >= matrix->nz )
	{
		REprintf("sparGetPoint error: Point out of boundaries\n");
		return 0;
	}

	return sparGetCpp( matrix, i, j, k );
}

// [[Rcpp::export]]
sparVector sparGetArray( SEXP xp, int xi, int xf )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparGetArray error: NULL instance\n");
		sparVector out(0);
		return out;
	}

	if( xf < xi )
	{
		REprintf("sparGetArray error: End position must be greater than start position\n");
		sparVector out(0);
		return out;
	}

	int nx, ny, nz;
	nx = matrix->nx;
	ny = matrix->ny;
	nz = matrix->nz;

	long n, nxy;
	nxy = (long) nx * (long) ny;
	n = nxy * (long) nz;

	if( xi < 0 || xf >= n )
	{
		REprintf("sparGetArray error: Range out of boundaries\n");
		sparVector out(0);
		return out;
	}

	int i, j , k;

	sparVector out( xf - xi + 1 );

	// xi and xf are 0-based linear positions; the output starts at position xi
	for( n=xi ; n<=xf ; n++ )
	{
		k = (int)( n / nxy );
		j = (int)( ( n - k * nxy ) / nx );
		i = (int)( n - k * nxy - (long) j * nx );
		out[n - xi] = sparGetCpp( matrix, i, j, k );
	}

	return out;
}

// [[Rcpp::export]]
sparVector sparGetBlock( SEXP xp, IntegerVector veci, IntegerVector vecf )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparGetBlock error: NULL instance\n");
		sparVector out(0);
		return out;
	}

	if( veci.size() != 3 )
	{
		REprintf("sparGetBlock error: Wrong start range size (%lld)\n", (long long)veci.size());
		sparVector out(0);
		return out;
	}

	if( vecf.size() != 3 )
	{
		REprintf("sparGetBlock error: Wrong end range size (%lld)\n", (long long)vecf.size());
		sparVector out(0);
		return out;
	}

	int xi, yi, zi;
	int xf, yf, zf;

	xi = veci[0];
	yi = veci[1];
	zi = veci[2];
	xf = vecf[0];
	yf = vecf[1];
	zf = vecf[2];

	if( xi > xf || yi > yf || zi > zf )
	{
		REprintf("sparGetBlock error: End range must be greater than start range\n");
		sparVector out(0);
		return out;
	}

	if( xi < 0 || yi < 0 || zi < 0 || xi >= matrix->nx || yi >= matrix->ny || zi >= matrix->nz ||
		xf < 0 || yf < 0 || zf < 0 || xf >= matrix->nx || yf >= matrix->ny || zf >= matrix->nz )
	{
		REprintf("sparGetBlock error: Range out of boundaries\n");
		sparVector out(0);
		return out;
	}

	long n;
	n = (long)( xf - xi + 1 ) * (long)( yf - yi + 1 ) * (long)( zf - zi + 1 );
	sparVector out(n);

	int i, j, k;

	n = 0;
	for( k=zi ; k<=zf ; k++ )
	{
		for( j=yi ; j<=yf ; j++ )
		{
			for( i=xi ; i<=xf ; i++ )
			{
				out[n] = sparGetCpp( matrix, i, j, k );
				n++;
			}
		}
	}

	return out;
}

// [[Rcpp::export]]
sparVector sparGet( SEXP xp, IntegerVector vecx, IntegerVector vecy, IntegerVector vecz )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparGet error: NULL instance\n");
		sparVector out(0);
		return out;
	}

	if( vecx.size() != matrix->nx )
	{
		REprintf("sparGet error: Wrong vector x size (%lld)\n", (long long)vecx.size());
		sparVector out(0);
		return out;
	}

	if( vecy.size() != matrix->ny )
	{
		REprintf("sparGet error: Wrong vector y size (%lld)\n", (long long)vecy.size());
		sparVector out(0);
		return out;
	}

	if( vecz.size() != matrix->nz )
	{
		REprintf("sparGet error: Wrong vector z size (%lld)\n", (long long)vecz.size());
		sparVector out(0);
		return out;
	}

	int nx, ny, nz;
	nx = matrix->nx;
	ny = matrix->ny;
	nz = matrix->nz;

	int i, j, k, n;
	n = 0;
	for( k=0 ; k<nz ; k++ )
	{
		if( vecz[k] == 1 )
		for( j=0 ; j<ny ; j++ )
		{
			if( vecy[j] == 1 )
			for( i=0 ; i<nx ; i++ )
			{
				if( vecx[i] == 1 )
				{
					n++;
				}
			}
		}
	}

	sparVector out(n);

	n = 0;
	for( k=0 ; k<nz ; k++ )
	{
		if( vecz[k] == 1 )
		for( j=0 ; j<ny ; j++ )
		{
			if( vecy[j] == 1 )
			for( i=0 ; i<nx ; i++ )
			{
				if( vecx[i] == 1 )
				{
					out[n] = sparGetCpp( matrix, i, j, k );
					n++;
				}
			}
		}
	}

	return out;
}

// [[Rcpp::export]]
SEXP sparExtractBlock( SEXP xp, IntegerVector veci, IntegerVector vecf )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparExtractBlock error: NULL instance\n");
		return sparNull();
	}

	if( veci.size() != 3 )
	{
		REprintf("sparExtractBlock error: Wrong start range size (%lld)\n", (long long)veci.size());
		return sparNull();
	}

	if( vecf.size() != 3 )
	{
		REprintf("sparExtractBlock error: Wrong end range size (%lld)\n", (long long)vecf.size());
		return sparNull();
	}

	int xi, yi, zi;
	int xf, yf, zf;

	xi = veci[0];
	yi = veci[1];
	zi = veci[2];
	xf = vecf[0];
	yf = vecf[1];
	zf = vecf[2];

	if( xi > xf || yi > yf || zi > zf )
	{
		REprintf("sparExtractBlock error: End range must be greater than start range\n");
		return sparNull();
	}

	if( xi < 0 || yi < 0 || zi < 0 || xi >= matrix->nx || yi >= matrix->ny || zi >= matrix->nz ||
		xf < 0 || yf < 0 || zf < 0 || xf >= matrix->nx || yf >= matrix->ny || zf >= matrix->nz )
	{
		REprintf("sparExtractBlock error: Range out of boundaries\n");
		return sparNull();
	}

	sparMatrix *matrix2;
	matrix2 = sparInitCpp( xf - xi + 1, yf - yi + 1, zf - zi + 1, matrix->bs, matrix->def );

	int i, j, k;
	int i2, j2, k2;

	k2 = 0;
	for( k=zi ; k<=zf ; k++ )
	{
		j2 = 0;
		for( j=yi ; j<=yf ; j++ )
		{
			i2 = 0;
			for( i=xi ; i<=xf ; i++ )
			{
				sparSetCpp( matrix2, i2, j2, k2, sparGetCpp( matrix, i, j, k ) );
				i2++;
			}
			j2++;
		}
		k2++;
	}

	// Wrap the pointer as an external pointer
	sparXPtr pointer(matrix2, true);
	return pointer;
}


// [[Rcpp::export]]
SEXP sparExtract( SEXP xp, IntegerVector vecx, IntegerVector vecy, IntegerVector vecz )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparExtract error: NULL instance\n");
		return sparNull();
	}

	if( vecx.size() != matrix->nx )
	{
		REprintf("sparExtract error: Wrong vector x size (%lld)\n", (long long)vecx.size());
		return sparNull();
	}

	if( vecy.size() != matrix->ny )
	{
		REprintf("sparExtract error: Wrong vector y size (%lld)\n", (long long)vecy.size());
		return sparNull();
	}

	if( vecz.size() != matrix->nz )
	{
		REprintf("sparExtract error: Wrong vector z size (%lld)\n", (long long)vecz.size());
		return sparNull();
	}

	int n1x, n1y, n1z;
	int n2x, n2y, n2z;
	int i, j, k;

	n1x = matrix->nx;
	n1y = matrix->ny;
	n1z = matrix->nz;

	n2x = 0;
	for( i=0 ; i<n1x ; i++ )
	{
		if( vecx[i] == 1 )
		{
			n2x++;
		}
	}

	n2y = 0;
	for( j=0 ; j<n1y ; j++ )
	{
		if( vecy[j] == 1 )
		{
			n2y++;
		}
	}

	n2z = 0;
	for( k=0 ; k<n1z ; k++ )
	{
		if( vecz[k] == 1 )
		{
			n2z++;
		}
	}

	if( n2x <= 0 || n2y <= 0 || n2z <= 0 )
	{
		REprintf("sparExtract error: Matrix size must be positive\n");
		return sparNull();
	}

	sparMatrix *matrix2;
	matrix2 = sparInitCpp( n2x, n2y, n2z, matrix->bs, matrix->def );

	int i2, j2, k2;

	for( k=k2=0 ; k<n1z ; k++ )
	{
		if( vecz[k] == 1 )
		{
			for( j=j2=0 ; j<n1y ; j++ )
			{
				if( vecy[j] == 1 )
				{
					for( i=i2=0 ; i<n1x ; i++ )
					{
						if( vecx[i] == 1 )
						{
							sparSetCpp( matrix2, i2, j2, k2, sparGetCpp( matrix, i, j, k ) );
							i2++;
						}
					}
					j2++;
				}
			}
			k2++;
		}
	}

	// Wrap the pointer as an external pointer
	sparXPtr pointer(matrix2, true);
	return pointer;
}

// [[Rcpp::export]]
SEXP sparDuplicate( SEXP xp )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix1 = xp2;

	if( matrix1 == NULL )
	{
		REprintf("sparDuplicate error: NULL instance\n");
		return sparNull();
	}

	sparMatrix *matrix2;
	matrix2 = (sparMatrix*) malloc(sizeof(sparMatrix));

	matrix2->nx  = matrix1->nx;
	matrix2->ny  = matrix1->ny;
	matrix2->nz  = matrix1->nz;

	matrix2->mx  = matrix1->mx;
	matrix2->my  = matrix1->my;
	matrix2->mz  = matrix1->mz;

	matrix2->bs  = matrix1->bs;
	matrix2->bs2 = matrix1->bs2;
	matrix2->bs3 = matrix1->bs3;

	matrix2->px  = matrix1->px;
	matrix2->py  = matrix1->py;
	matrix2->pz  = matrix1->pz;

	matrix2->def = matrix1->def;

	int n;
	n = matrix2->mx * matrix2->my * matrix2->mz;

	matrix2->blockValue = (sparType*) calloc( n, sizeof(sparType) ); // Sets to 0s
	matrix2->blockData = (sparType**) calloc( n, sizeof(sparType*) ); // Sets to NULLs

	int i;
	for( i = 0 ; i < n ; i++ )
	{
		if( matrix1->blockData[i] != NULL )
		{
			matrix2->blockData[i] = (sparType*) calloc( matrix2->bs3, sizeof(sparType) );
			memcpy( matrix2->blockData[i], matrix1->blockData[i], matrix2->bs3 * sizeof(sparType) );
		}
		else
		{
			matrix2->blockValue[i] = matrix1->blockValue[i];
			matrix2->blockData[i] = NULL;
		}
	}

	// Wrap the pointer as an external pointer
	sparXPtr pointer(matrix2, true);
	return pointer;
}

int sparNotBinary ( sparMatrix *matrix )
{
	int i, j, k;
	int nx, ny, nz;
	sparType value;

	nx = matrix->nx;
	ny = matrix->ny;
	nz = matrix->nz;

	sparType one;
	one = (sparType)( 1.0 );
	sparType zero;
	zero = (sparType)( 0.0 );

	for( k=0 ; k<nz ; k++ )
	{
		#ifdef VERBOSE
		printf("                                        ");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("Checking: %.1f%c [RAM usage %.0fMB]", 100.0*(double)k/(double)nz, '%', ( sparMemoryCpp(matrix) ) / 1024. / 1024.);
		fflush(stdout);
		#endif
		for( j=0 ; j<ny ; j++ )
		{
			for( i=0 ; i<nx ; i++ )
			{
				value = sparGetCpp(matrix, i, j, k);
				if( !( value == zero || value == one || value <= SPAR_NA ) ) // 0 or 1 or NA
				{
					return 1;
				}
			}
		}
	}
	#ifdef VERBOSE
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("                                        ");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	#endif
	return 0;
}

double sparMemoryBsCpp( sparMatrix *matrix, int bs )
{
	int bs3;

	bs3 = bs * bs * bs;

	int nx, ny, nz;
	int mx, my, mz;

	nx = matrix->nx;
	ny = matrix->ny;
	nz = matrix->nz;

	mx = (int)( ( nx + bs - 1 ) / bs );
	my = (int)( ( ny + bs - 1 ) / bs );
	mz = (int)( ( nz + bs - 1 ) / bs );

	double size;

	size = ( (double)(sizeof(sparType)) + (double)(sizeof(sparType*)) ) * (double)(mx) * (double)(my) * (double)(mz);

	int i1, j1, k1;
	int i, j, k;
	int allTheSame;
	sparType first;

	for( k1=0 ; k1<mz ; k1++ )
	{
		for( j1=0 ; j1<my ; j1++ )
		{
			for( i1=0 ; i1<mx ; i1++ )
			{
				allTheSame = 1;
				first = sparGetCpp( matrix, i1 * bs, j1 * bs, k1 * bs );
				for( k = 0 ; k < bs ; k++ )
				{
					if( k1 * bs + k < nz ) // Avoid points from partial blocks
					for( j = 0 ; j < bs ; j++ )
					{
						if( j1 * bs + j < ny ) // Idem
						for( i = 0 ; i < bs ; i++ )
						{
							if( i1 * bs + i < nx ) // Idem
							if( sparGetCpp( matrix, i1 * bs + i, j1 * bs + j, k1 * bs + k ) != first )
							{
								allTheSame = 0;
								i = j = k = bs;
							}
						}
					}
				}
				if( allTheSame == 0 )
				{
					size = size + (double)( sizeof(sparType) ) * (double)( bs3 );
				}
			}
		}
	}

	return size;
}

// [[Rcpp::export]]
SEXP sparOptimizeBs( SEXP xp )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparOptimizeBs error: NULL instance\n");
		return sparNull();
	}

	int nx, ny, nz;
	nx = matrix->nx;
	ny = matrix->ny;
	nz = matrix->nz;

	sparType def;
	def = matrix->def;

	int i, j, k;
	int bs[10] = { 2, 3, 4, 6, 8, 10 };
	int bestBs;
	double memory, bestMemory;

	bestBs = bs[0];
	bestMemory = sparMemoryBsCpp( matrix, bs[0] );
	for( i=1 ; i<6 ; i++ )
	{
		memory = sparMemoryBsCpp( matrix, bs[i] );
		if( memory < bestMemory )
		{
			bestBs = bs[i];
			bestMemory = memory;
		}
	}

	sparMatrix *matrix2;
	matrix2 = sparInitCpp( nx, ny, nz, bestBs, def );

	for( k=0 ; k<nz ; k++ )
	{
		for( j=0 ; j<ny ; j++ )
		{
			for( i=0 ; i<nx ; i++ )
			{
				sparSetCpp( matrix2, i, j, k, sparGetCpp( matrix, i, j, k ) );
			}
		}
	}

	// The input matrix is left untouched: it stays valid and is released by its
	// own finalizer (or by sparFree). Periodicity is carried over.
	matrix2->px = matrix->px;
	matrix2->py = matrix->py;
	matrix2->pz = matrix->pz;

	// Wrap the pointer as an external pointer
	sparXPtr pointer(matrix2, true);
	return pointer;
}


// [[Rcpp::export]]
void sparReadCharFile( SEXP xp, SEXP xfname )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	std::string fname = Rcpp::as<std::string>(xfname); 

	if( matrix == NULL )
	{
		REprintf("sparReadCharFile error: NULL instance\n");
		return;
	}

	FILE *fp = fopen(fname.c_str(), "r");
	if( fp == NULL )
	{
		REprintf("sparReadCharFile error: Can't open %s\n", fname.c_str());
		return;
	}

	int i, j, k;
	char value;
	int nx, ny, nz;

	nx = matrix->nx;
	ny = matrix->ny;
	nz = matrix->nz;

	for( k=0 ; k<nz ; k++ )
	{
		#ifdef VERBOSE
		printf("                                        ");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("Reading: %.1f%c [RAM usage %.0fMB]", 100.0*(double)k/(double)nz, '%', sparMemoryCpp(matrix) / 1024. / 1024.);
		fflush(stdout);
		#endif
		for( j=0 ; j<ny ; j++ )
		{
			for( i=0 ; i<nx ; i++ )
			{
				if( fscanf(fp, "%c", &value) != 1 )
				{
					REprintf("sparReadCharFile error: Unexpected end of file\n");
					fclose(fp);
					return;
				}
				sparSetCpp(matrix, i, j, k, value);
			}
		}
	}

	fclose(fp);
	#ifdef VERBOSE
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("                                        ");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	#endif
}

// [[Rcpp::export]]
void sparWrite( SEXP xp, SEXP xfile )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparWrite error: NULL instance\n");
		return;
	}
	#ifdef VERBOSE
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("                                        ");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	#endif

	std::string file = Rcpp::as<std::string>(xfile);
	FILE *fp = fopen(file.c_str(), "wb");

	if( fp == NULL )
	{
		REprintf("sparWrite error: Can't open %s for writting\n", file.c_str());
		return;
	}

	char dataType[] = SHOW_DEFINE(sparType);
	char head[1024];

	if( dataType[0] == 'i' )
	{
		snprintf(head, sizeof(head), "spar%c%c", 0, 0); // spar(version)
										 // 00 = 1 block level, integer
	}
	else if( dataType[0] == 'f' )
	{
		snprintf(head, sizeof(head), "spar%c%c", 0, 1); // spar(version)
										 // 01 = 1 block level, float
	}
	else
	{
		REprintf("sparWrite error: Not supported data type %s\n", SHOW_DEFINE(sparType));
		return;
	}

	fwrite(head, 6, 1, fp);

	fwrite(&(matrix->nx) , sizeof(int), 1, fp);
	fwrite(&(matrix->ny) , sizeof(int), 1, fp);
	fwrite(&(matrix->nz) , sizeof(int), 1, fp);

	fwrite(&(matrix->mx) , sizeof(int), 1, fp);
	fwrite(&(matrix->my) , sizeof(int), 1, fp);
	fwrite(&(matrix->mz) , sizeof(int), 1, fp);

	fwrite(&(matrix->bs) , sizeof(int), 1, fp);
	fwrite(&(matrix->bs2), sizeof(int), 1, fp);
	fwrite(&(matrix->bs3), sizeof(int), 1, fp);

	fwrite(&(matrix->px) , sizeof(int), 1, fp);
	fwrite(&(matrix->py) , sizeof(int), 1, fp);
	fwrite(&(matrix->pz) , sizeof(int), 1, fp);

	fwrite(&(matrix->def), sizeof(sparType), 1, fp);

	int i, n;
	n = matrix->mx * matrix->my * matrix->mz;

	fwrite(matrix->blockValue, sizeof(sparType), n, fp);

	char j;
	for( i=0 ; i<n ; i++ )
	{
		if( matrix->blockData[i] != NULL )
		{
			j = 1;
			fwrite(&j, sizeof(char), 1, fp);
		}
		else
		{
			j = 0;
			fwrite(&j, sizeof(char), 1, fp);
		}
	}

	for( i=0 ; i<n ; i++ )
	{
		if( matrix->blockData[i] != NULL )
		{
			fwrite(matrix->blockData[i], sizeof(sparType), matrix->bs3, fp);
		}
	}

	fclose(fp);
}

// [[Rcpp::export]]
SEXP sparRead( SEXP xfile )
{
	std::string file = Rcpp::as<std::string>(xfile);
	FILE *fp = fopen(file.c_str(), "rb");

	if( fp == NULL )
	{
		REprintf("sparRead error: Can't open %s for reading\n", file.c_str());
		return sparNull();
	}

	char head[1024];
	if( fread(head, 6, 1, fp) != 1 )
	{
		REprintf("sparRead error: Could not read header from %s\n", file.c_str());
		fclose(fp);
		return sparNull();
	}

	if( head[0] != 's' || head[1] != 'p' || head[2] != 'a' || head[3] != 'r' )
	{
		REprintf("sparRead error: Not a spar file");
		return sparNull();
	}

	if( head[4] != 0 )
	{
		REprintf("sparRead error: Unknown spar format version");
		return sparNull();
	}

	char dataType[] = SHOW_DEFINE(sparType);

	if( dataType[0] == 'i'  )
	{
		if( head[5] != 0 )
		{
			REprintf("sparRead error: Data type not integer");
			return sparNull();
		}
	}
	else if( dataType[0] == 'f' )
	{
		if( head[5] != 1 )
		{
			REprintf("sparRead error: Data type not float");
			return sparNull();
		}
	}
	else
	{
		REprintf("sparRead error: Not supported data type %s\n", SHOW_DEFINE(sparType));
		return sparNull();
	}

	int nx, ny, nz;
	int mx, my, mz;
	int bs, bs2, bs3;
	int px, py, pz;
	sparType def;

	size_t nread = 0;
	nread += fread(&nx  , sizeof(int), 1, fp);
	nread += fread(&ny  , sizeof(int), 1, fp);
	nread += fread(&nz  , sizeof(int), 1, fp);

	nread += fread(&mx  , sizeof(int), 1, fp);
	nread += fread(&my  , sizeof(int), 1, fp);
	nread += fread(&mz  , sizeof(int), 1, fp);

	nread += fread(&bs  , sizeof(int), 1, fp);
	nread += fread(&bs2 , sizeof(int), 1, fp);
	nread += fread(&bs3 , sizeof(int), 1, fp);

	nread += fread(&px  , sizeof(int), 1, fp);
	nread += fread(&py  , sizeof(int), 1, fp);
	nread += fread(&pz  , sizeof(int), 1, fp);

	nread += fread(&def , sizeof(sparType), 1, fp);

	if( nread != 13 )
	{
		REprintf("sparRead error: Could not read header fields\n");
		fclose(fp);
		return sparNull();
	}

	sparMatrix *matrix;
	matrix = (sparMatrix*) malloc(sizeof(sparMatrix));

	matrix->nx  = nx;
	matrix->ny  = ny;
	matrix->nz  = nz;

	matrix->mx  = mx;
	matrix->my  = my;
	matrix->mz  = mz;

	matrix->bs  = bs;
	matrix->bs2 = bs2;
	matrix->bs3 = bs3;

	matrix->px  = px;
	matrix->py  = py;
	matrix->pz  = pz;

	matrix->def = def;

	if( nx <= 0 || ny <= 0 || nz <= 0 )
	{
		REprintf("sparWrite error: Matrix size must be positive\n");
		return sparNull();
	}
	else if( bs <= 0 )
	{
		REprintf("sparWrite error: Block size must be positive\n");
		return sparNull();
	}

	int n;
	n = mx * my * mz;

	matrix->blockValue = (sparType*) calloc( n, sizeof(sparType) ); // Sets to 0s
	matrix->blockData = (sparType**) calloc( n, sizeof(sparType*) ); // Sets to NULLs

	if( fread(matrix->blockValue, sizeof(sparType), n, fp) != (size_t)n )
	{
		REprintf("sparRead error: Could not read block values\n");
		fclose(fp);
		return sparNull();
	}

	char *blockData;
	blockData = (char*) calloc( n, sizeof(char) );

	if( fread(blockData, sizeof(char), n, fp) != (size_t)n )
	{
		REprintf("sparRead error: Could not read block flags\n");
		fclose(fp);
		return sparNull();
	}

	int i;
	for( i=0 ; i<n ; i++ )
	{
		if( blockData[i] == 1 )
		{
			matrix->blockData[i] = (sparType*) calloc( bs3, sizeof(sparType) );
			if( fread(matrix->blockData[i], sizeof(sparType), bs3, fp) != (size_t)bs3 )
			{
				REprintf("sparRead error: Could not read block %d\n", i);
				fclose(fp);
				return sparNull();
			}
		}
		else
		{
			matrix->blockData[i] = NULL;
		}
	}

	fclose(fp);

	// Wrap the pointer as an external pointer
	sparXPtr pointer(matrix, true);
	return pointer;
}

// [[Rcpp::export]]
void sparResize( SEXP xp, IntegerVector dim )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparResize error: NULL instance\n");
		return;
	}

	if( dim.size() != 3 )
	{
		REprintf("sparResize error: Wrong dim size (%lld)\n", (long long)dim.size());
		return;
	}

	int nx, ny, nz;
	nx = dim[0];
	ny = dim[1];
	nz = dim[2];

	if( nx <= 0 || ny <= 0 || nz <= 0 )
	{
		REprintf("sparResize error: Matrix size must be positive\n");
		return;
	}

	int bs;
	bs = matrix->bs;

	// Block grid size
	int mx, my, mz;

	sparType def;
	def = matrix->def;

	sparType *blockValue;
	sparType **blockData;

	int i, j, k;
	int n;

	// Expand x
	if( nx > matrix->nx )
	{
		mx = (int)( ( nx + bs - 1 ) / bs );
		my = matrix->my;
		mz = matrix->mz;

		n = mx * my * mz;
		blockValue = (sparType*) calloc( n, sizeof(sparType) ); // Sets to 0s
		blockData = (sparType**) calloc( n, sizeof(sparType*) ); // Sets to NULLs

		// Copy existing blocks
		for( k = 0 ; k < mz ; k++ )
		{
			for( j = 0 ; j < my ; j++ )
			{
				for( i = 0 ; i < matrix->mx ; i++ )
				{
					blockValue[ i + mx * j + mx * my * k ]
						= matrix->blockValue[ i + matrix->mx * j + matrix->mx * matrix->my * k ];
					blockData[ i + mx * j + mx * my * k ]
						= matrix->blockData[ i + matrix->mx * j + matrix->mx * matrix->my * k ];
				}
			}
		}
		// Create new blocks
		for( k = 0 ; k < mz ; k++ )
		{
			for( j = 0 ; j < my ; j++ )
			{
				for( i = matrix->mx ; i < mx ; i++ )
				{
					blockValue[ i + mx * j + mx * my * k ] = def;
				}
			}
		}

		int xi, xf;
		xi = matrix->nx;
		xf = matrix->bs * matrix->mx;
		if( xf > nx )
		{
			xf = nx - 1;
		}

		matrix->nx = nx;
		matrix->mx = mx;

		free(matrix->blockData);
		free(matrix->blockValue);

		matrix->blockData = blockData;
		matrix->blockValue = blockValue;

		// Clean partial blocks expanded
		for( k = 0 ; k < matrix->nz ; k++ )
		{
			for( j = 0 ; j < matrix->ny ; j++ )
			{
				for( i = xi ; i < xf ; i++ )
				{
					sparSetCpp( matrix, i, j, k, def );
				}
			}
		}
	}
	// Shrink x
	else if( nx < matrix->nx )
	{
		mx = (int)( ( nx + bs - 1 ) / bs );
		my = matrix->my;
		mz = matrix->mz;

		n = mx * my * mz;
		blockValue = (sparType*) calloc( n, sizeof(sparType) ); // Sets to 0s
		blockData = (sparType**) calloc( n, sizeof(sparType*) ); // Sets to NULLs

		// Copy existing blocks
		for( k = 0 ; k < mz ; k++ )
		{
			for( j = 0 ; j < my ; j++ )
			{
				for( i = 0 ; i < mx ; i++ )
				{
					blockValue[ i + mx * j + mx * my * k ]
						= matrix->blockValue[ i + matrix->mx * j + matrix->mx * matrix->my * k ];
					blockData[ i + mx * j + mx * my * k ]
						= matrix->blockData[ i + matrix->mx * j + matrix->mx * matrix->my * k ];
				}
			}
		}

		// Free excedent blocks
		for( k = 0 ; k < mz ; k++ )
		{
			for( j = 0 ; j < my ; j++ )
			{
				for( i = mx ; i < matrix->mx ; i++ )
				{
					if( matrix->blockData[ i + matrix->mx * j + matrix->mx * matrix->my * k ] != NULL)
					{
						free( matrix->blockData[ i + matrix->mx * j + matrix->mx * matrix->my * k ] );
					}
				}
			}
		}

		matrix->nx = nx;
		matrix->mx = mx;

		free(matrix->blockData);
		free(matrix->blockValue);

		matrix->blockData = blockData;
		matrix->blockValue = blockValue;
	}

	// Expand y
	if( ny > matrix->ny )
	{
		mx = matrix->mx;
		my = (int)( ( ny + bs - 1 ) / bs );
		mz = matrix->mz;

		n = mx * my * mz;
		blockValue = (sparType*) calloc( n, sizeof(sparType) ); // Sets to 0s
		blockData = (sparType**) calloc( n, sizeof(sparType*) ); // Sets to NULLs

		// Copy existing blocks
		for( k = 0 ; k < mz ; k++ )
		{
			for( j = 0 ; j < matrix->my ; j++ )
			{
				for( i = 0 ; i < mx ; i++ )
				{
					blockValue[ i + mx * j + mx * my * k ]
						= matrix->blockValue[ i + matrix->mx * j + matrix->mx * matrix->my * k ];
					blockData[ i + mx * j + mx * my * k ]
						= matrix->blockData[ i + matrix->mx * j + matrix->mx * matrix->my * k ];
				}
			}
		}
		// Create new blocks
		for( k = 0 ; k < mz ; k++ )
		{
			for( j = matrix->my ; j < my ; j++ )
			{
				for( i = 0 ; i < mx ; i++ )
				{
					blockValue[ i + mx * j + mx * my * k ] = def;
				}
			}
		}

		int yi, yf;
		yi = matrix->ny;
		yf = matrix->bs * matrix->my;
		if( yf > ny )
		{
			yf = ny - 1;
		}

		matrix->ny = ny;
		matrix->my = my;

		free(matrix->blockData);
		free(matrix->blockValue);

		matrix->blockData = blockData;
		matrix->blockValue = blockValue;

		// Clean partial blocks expanded
		for( k = 0 ; k < matrix->nz ; k++ )
		{
			for( j = yi ; j < yf ; j++ )
			{
				for( i = 0 ; i < matrix->nx ; i++ )
				{
					sparSetCpp( matrix, i, j, k, def );
				}
			}
		}
	}
	// Shrink y
	else if( ny < matrix->ny )
	{
		mx = matrix->mx;
		my = (int)( ( ny + bs - 1 ) / bs );
		mz = matrix->mz;

		n = mx * my * mz;
		blockValue = (sparType*) calloc( n, sizeof(sparType) ); // Sets to 0s
		blockData = (sparType**) calloc( n, sizeof(sparType*) ); // Sets to NULLs

		// Copy existing blocks
		for( k = 0 ; k < mz ; k++ )
		{
			for( j = 0 ; j < my ; j++ )
			{
				for( i = 0 ; i < mx ; i++ )
				{
					blockValue[ i + mx * j + mx * my * k ]
						= matrix->blockValue[ i + matrix->mx * j + matrix->mx * matrix->my * k ];
					blockData[ i + mx * j + mx * my * k ]
						= matrix->blockData[ i + matrix->mx * j + matrix->mx * matrix->my * k ];
				}
			}
		}

		// Free excedent blocks
		for( k = 0 ; k < mz ; k++ )
		{
			for( j = my ; j < matrix->my ; j++ )
			{
				for( i = 0 ; i < mx ; i++ )
				{
					if( matrix->blockData[ i + matrix->mx * j + matrix->mx * matrix->my * k ] != NULL)
					{
						free( matrix->blockData[ i + matrix->mx * j + matrix->mx * matrix->my * k ] );
					}
				}
			}
		}

		matrix->ny = ny;
		matrix->my = my;

		free(matrix->blockData);
		free(matrix->blockValue);

		matrix->blockData = blockData;
		matrix->blockValue = blockValue;
	}

	// Expand z
	if( nz > matrix->nz )
	{
		mx = matrix->mx;
		my = matrix->my;
		mz = (int)( ( nz + bs - 1 ) / bs );

		n = mx * my * mz;
		blockValue = (sparType*) calloc( n, sizeof(sparType) ); // Sets to 0s
		blockData = (sparType**) calloc( n, sizeof(sparType*) ); // Sets to NULLs

		// Copy existing blocks
		for( k = 0 ; k < matrix->mz ; k++ )
		{
			for( j = 0 ; j < my ; j++ )
			{
				for( i = 0 ; i < mx ; i++ )
				{
					blockValue[ i + mx * j + mx * my * k ]
						= matrix->blockValue[ i + matrix->mx * j + matrix->mx * matrix->my * k ];
					blockData[ i + mx * j + mx * my * k ]
						= matrix->blockData[ i + matrix->mx * j + matrix->mx * matrix->my * k ];
				}
			}
		}
		// Create new blocks
		for( k = matrix->mz ; k < mz ; k++ )
		{
			for( j = 0 ; j < my ; j++ )
			{
				for( i = 0 ; i < mx ; i++ )
				{
					blockValue[ i + mx * j + mx * my * k ] = def;
				}
			}
		}

		int zi, zf;
		zi = matrix->nz;
		zf = matrix->bs * matrix->mz;
		if( zf > nz )
		{
			zf = nz - 1;
		}

		matrix->nz = nz;
		matrix->mz = mz;

		free(matrix->blockData);
		free(matrix->blockValue);

		matrix->blockData = blockData;
		matrix->blockValue = blockValue;

		// Clean partial blocks expanded
		for( k = zi ; k < zf ; k++ )
		{
			for( j = 0 ; j < matrix->ny ; j++ )
			{
				for( i = 0 ; i < matrix->nx ; i++ )
				{
					sparSetCpp( matrix, i, j, k, def );
				}
			}
		}
	}
	// Shrink y
	else if( nz < matrix->nz )
	{
		mx = matrix->mx;
		my = matrix->my;
		mz = (int)( ( nz + bs - 1 ) / bs );

		n = mx * my * mz;
		blockValue = (sparType*) calloc( n, sizeof(sparType) ); // Sets to 0s
		blockData = (sparType**) calloc( n, sizeof(sparType*) ); // Sets to NULLs

		// Copy existing blocks
		for( k = 0 ; k < mz ; k++ )
		{
			for( j = 0 ; j < my ; j++ )
			{
				for( i = 0 ; i < mx ; i++ )
				{
					blockValue[ i + mx * j + mx * my * k ]
						= matrix->blockValue[ i + matrix->mx * j + matrix->mx * matrix->my * k ];
					blockData[ i + mx * j + mx * my * k ]
						= matrix->blockData[ i + matrix->mx * j + matrix->mx * matrix->my * k ];
				}
			}
		}

		// Free excedent blocks
		for( k = mz ; k < matrix->mz ; k++ )
		{
			for( j = 0 ; j < my ; j++ )
			{
				for( i = 0 ; i < mx ; i++ )
				{
					if( matrix->blockData[ i + matrix->mx * j + matrix->mx * matrix->my * k ] != NULL)
					{
						free( matrix->blockData[ i + matrix->mx * j + matrix->mx * matrix->my * k ] );
					}
				}
			}
		}

		matrix->nz = nz;
		matrix->mz = mz;

		free(matrix->blockData);
		free(matrix->blockValue);

		matrix->blockData = blockData;
		matrix->blockValue = blockValue;
	}
}

// [[Rcpp::export]]
void sparThreshold( SEXP xp, sparType thres, bool lower = true )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	int i, j, k;
	sparType value;
	int nx, ny, nz;

	sparType one;
	one = (sparType)( 1.0 );
	sparType zero;
	zero = (sparType)( 0.0 );

	nx = matrix->nx;
	ny = matrix->ny;
	nz = matrix->nz;

	for( k=0 ; k<nz ; k++ )
	{
		#ifdef VERBOSE
		printf("                                        ");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("Threshold: %.1f%c [RAM usage %.0fMB]", 100.0*(double)k/(double)nz, '%', sparMemoryCpp(matrix) / 1024. / 1024.);
		fflush(stdout);
		#endif
		for( j=0 ; j<ny ; j++ )
		{
			for( i=0 ; i<nx ; i++ )
			{
				value = sparGetCpp(matrix, i, j, k);
        if( value <= SPAR_NA )
				{
					// NA
				}
				// lower: flag the cells at or below the threshold;
				// otherwise flag the cells at or above it
				else if( lower ? ( value > thres ) : ( value < thres ) )
				{
					sparSetCpp(matrix, i, j, k, zero);
				}
				else
				{
					sparSetCpp(matrix, i, j, k, one);
				}
			}
		}
	}
	#ifdef VERBOSE
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("                                        ");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	#endif
}

void sparPartialSum( sparMatrix *matrix, sparMatrix *partialSum, int i1, int j1, int k1 )
{
	int i, j, k, sum;
	int i2, j2, k2;
	int mx, my, mz;
	int nx, ny, nz;
	int bs;

	mx = matrix->mx;
	my = matrix->my;
	mz = matrix->mz;

	nx = matrix->nx;
	ny = matrix->ny;
	nz = matrix->nz;

	bs = matrix->bs;

	if( i1 >= 0 && i1 < mx && j1 >= 0 && j1 < my && k1 >= 0 && k1 < mz )
	{
		for( k = 0 ; k < bs ; k++ )
		{
			k2 = k1 * bs + k;
			if( k2 < nz ) // Avoid points from partial blocks
			for( j = 0 ; j < bs ; j++ )
			{
				j2 = j1 * bs + j;
				if( j2 < ny ) // Idem
				for( i = 0 ; i < bs ; i++ )
				{
					i2 = i1 * bs + i;
					if( i2 < nx ) // Idem
					{
						sum = sparGet2Cpp(matrix, i2, j2, k2);
						if( i2 > 0 )
						{
							sum = sum + sparGet2Cpp(partialSum, i2-1, j2, k2);
							if( j2 > 0 )
							{
								sum = sum - sparGet2Cpp(partialSum, i2-1, j2-1, k2);
								if( k2 > 0 )
								{
									sum = sum + sparGet2Cpp(partialSum, i2-1, j2-1, k2-1);
								}
							}
							if( k2 > 0 )
							{
								sum = sum - sparGet2Cpp(partialSum, i2-1, j2, k2-1);
							}
						}
						if( j2 > 0 )
						{
							sum = sum + sparGet2Cpp(partialSum, i2, j2-1, k2);
							if( k2 > 0 )
							{
								sum = sum - sparGet2Cpp(partialSum, i2, j2-1, k2-1);
							}
						}
						if( k2 > 0 )
						{
							sum = sum + sparGet2Cpp(partialSum, i2, j2, k2-1);
						}
						sparSetCpp(partialSum, i2, j2, k2, sum);
					}
				}
			}
		}
	}
	else
	{
		REprintf("sparPartialSum error: Block out of boundaries (%d, %d, %d)\n", i1, j1, k1);
		return;
	}
}

void sparKernelSum( sparMatrix *matrix, sparMatrix *partialSum, sparMatrix *kernelSum, int i1, int j1, int k1, int ksx, int ksy, int ksz, sparType target )
{
	int i, j, k;
	int i2, j2, k2;
	int i3, j3, k3;
	int i4, j4, k4;
	int mx, my, mz;
	int nx, ny, nz;
	int bs;
	sparType sum;

	sparType one;
	one = (sparType)( 1.0 );
	sparType zero;
	zero = (sparType)( 0.0 );

	mx = partialSum->mx;
	my = partialSum->my;
	mz = partialSum->mz;

	nx = partialSum->nx;
	ny = partialSum->ny;
	nz = partialSum->nz;

	bs = partialSum->bs;

	if( i1 >= 0 && i1 < mx && j1 >= 0 && j1 < my && k1 >= 0 && k1 < mz )
	{
		if( target == one || target == zero ) // Valid target
		{
			for( k = 0 ; k < bs ; k++ )
			{
				k2 = k1 * bs + k;
				if( k2 < nz ) // Avoid points from partial blocks
				for( j = 0 ; j < bs ; j++ )
				{
					j2 = j1 * bs + j;
					if( j2 < ny ) // idem
					for( i = 0 ; i < bs ; i++ )
					{
						i2 = i1 * bs + i;
						if( sparGetCpp(matrix, i2, j2, k2) == target && i2 < nx ) // If matches the target
						{
							i3 = i2 - ksx - 1;
							j3 = j2 - ksy - 1;
							k3 = k2 - ksz - 1;

							i4 = i2 + ksx;
							if( i4 >= nx ) i4 = nx - 1;
							j4 = j2 + ksy;
							if( j4 >= ny ) j4 = ny - 1;
							k4 = k2 + ksz;
							if( k4 >= nz ) k4 = nz - 1;

							sum = sparGetCpp(partialSum, i4, j4, k4);
							if( i3 >= 0 )
							{
								sum = sum - sparGetCpp(partialSum, i3, j4, k4);
								if( j3 >= 0 )
								{
									sum = sum + sparGetCpp(partialSum, i3, j3, k4);
									if( k3 >= 0 )
									{
										sum = sum - sparGetCpp(partialSum, i3, j3, k3);
									}
								}
								if( k3 >= 0 )
								{
									sum = sum + sparGetCpp(partialSum, i3, j4, k3);
								}
							}
							if( j3 >= 0 )
							{
								sum = sum - sparGetCpp(partialSum, i4, j3, k4);
								if( k3 >= 0 )
								{
									sum = sum + sparGetCpp(partialSum, i4, j3, k3);
								}
							}
							if( k3 >= 0 )
							{
								sum = sum - sparGetCpp(partialSum, i4, j4, k3);
							}

							if( sum < zero )
							{
								REprintf("sparKernelSum error: Overfloat (TODO fix)\n");
								/*REprintf(" %d ", sparGetCpp(partialSum, i3, j3, k3));
								REprintf("%d ",  sparGetCpp(partialSum, i3, j3, k4));
								REprintf("%d ",  sparGetCpp(partialSum, i3, j4, k3));
								REprintf("%d ",  sparGetCpp(partialSum, i3, j4, k4));
								REprintf("%d ",  sparGetCpp(partialSum, i4, j3, k3));
								REprintf("%d ",  sparGetCpp(partialSum, i4, j3, k4));
								REprintf("%d ",  sparGetCpp(partialSum, i4, j4, k3));
								REprintf("%d\n", sparGetCpp(partialSum, i4, j4, k4));
								REprintf(" %d %d %d\n", i2, j2, k2);
								REprintf(" %d %d %d\n", i3, j3, k3);
								REprintf(" %d %d %d\n", i4, j4, k4);*/
							}

							sparSetCpp(kernelSum, i2, j2, k2, sum);
						}
					}
				}
			}
		}
		else
		{
			for( k = 0 ; k < bs ; k++ )
			{
				k2 = k1 * bs + k;
				if( k2 < nz ) // Avoid points from partial blocks
				for( j = 0 ; j < bs ; j++ )
				{
					j2 = j1 * bs + j;
					if( j2 < ny ) // Idem
					for( i = 0 ; i < bs ; i++ )
					{
						i2 = i1 * bs + i;
						if( i2 < nx ) // Idem
						{
							i3 = i2 - ksx - 1;
							j3 = j2 - ksy - 1;
							k3 = k2 - ksz - 1;

							i4 = i2 + ksx;
							if( i4 >= nx ) i4 = nx - 1;
							j4 = j2 + ksy;
							if( j4 >= ny ) j4 = ny - 1;
							k4 = k2 + ksz;
							if( k4 >= nz ) k4 = nz - 1;

							sum = sparGetCpp(partialSum, i4, j4, k4);
							if( i3 >= 0 )
							{
								sum = sum - sparGetCpp(partialSum, i3, j4, k4);
								if( j3 >= 0 )
								{
									sum = sum + sparGetCpp(partialSum, i3, j3, k4);
									if( k3 >= 0 )
									{
										sum = sum - sparGetCpp(partialSum, i3, j3, k3);
									}
								}
								if( k3 >= 0 )
								{
									sum = sum + sparGetCpp(partialSum, i3, j4, k3);
								}
							}
							if( j3 >= 0 )
							{
								sum = sum - sparGetCpp(partialSum, i4, j3, k4);
								if( k3 >= 0 )
								{
									sum = sum + sparGetCpp(partialSum, i4, j3, k3);
								}
							}
							if( k3 >= 0 )
							{
								sum = sum - sparGetCpp(partialSum, i4, j4, k3);
							}

							if( sum < zero )
							{
								REprintf("sparKernelSum error: Overfloat (TODO fix)\n");
							}

							sparSetCpp(kernelSum, i2, j2, k2, sum);
						}
					}
				}
			}
		}
	}
	else
	{
		REprintf("sparKernelSum error: Block out of boundaries (%d, %d, %d)\n", i1, j1, k1);
		return;
	}
}

void sparClearBlock( sparMatrix *matrix, int i, int j, int k)
{
	int mx, my, mz, m;
	mx = matrix->mx;
	my = matrix->my;
	mz = matrix->mz;

	if( i >= 0 && i < mx && j >= 0 && j < my && k >= 0 && k < mz )
	{
		m = i + mx * ( j + my * k );
		if( matrix->blockData[m] != NULL )
		{
			free(matrix->blockData[m]);
			matrix->blockData[m] = NULL;
		}
		matrix->blockValue[m] = matrix->def;
	}
	else
	{
		REprintf("sparClearBlock error: Block out of boundaries (%d, %d, %d)\n", i, j, k);
		return;
	}
}

sparMatrix* sparKernelSum( sparMatrix *matrix, int ksx, int ksy, int ksz, int target )
{
	int ks;
	ks = ksx;
	if( ksy > ks )
	{
		ks = ksy;
	}
	if( ksz > ks )
	{
		ks = ksz;
	}

	int bs;
	bs = matrix->bs;

	// Fringes needed to compute kernel sums
	int thick;
	thick = 3 * ( ks / bs );
	if( ks % bs > 0 )
	{
		thick = thick + 3;
	}

	int nx, ny, nz;
	nx = matrix->nx;
	ny = matrix->ny;
	nz = matrix->nz;

	int mx, my, mz;
	mx = matrix->mx;
	my = matrix->my;
	mz = matrix->mz;

	sparMatrix *partialSum;
	partialSum = sparInitCpp( nx, ny, nz, bs, 0 );

	sparMatrix *kernelSum;
	kernelSum = sparInitCpp( nx, ny, nz, bs, 0 );

	int i, j, k, f;

	// Number of block fringes
	int nf;
	nf = mx + my + mz - 2;

	// Block count for progress info
	int count;
	count = 0;

	// Compute partial sums in first fringes
	for( i=0 ; i<thick ; i++ )
	{
		f = i;
		for( j=0 ; j<=f ; j++ )
		{
			if( j < mx )
			for( k=f-j ; k>=0 ; k-- )
			{
				if( k < my && f-j-k < mz )
					sparPartialSum( matrix, partialSum, j, k, f-j-k );
			}
		}
	}

	// Compute kernel sums in fringes
	for( i=0 ; i<nf ; i++ )
	{
		#ifdef VERBOSE
		printf("                                        ");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("Kernel sums: %.1f%c [RAM usage %.0fMB]", 100.0*(double)count/(double)mx/(double)my/(double)mz, '%', ( sparMemoryCpp(matrix) + sparMemoryCpp(partialSum) + sparMemoryCpp(kernelSum) ) / 1024. / 1024.);
		fflush(stdout);
		#endif

		// Compute partial sums in fringe i + thick
		f = i + thick;
		for( j=0 ; j<=f ; j++ )
		{
			if( j < mx )
			for( k=f-j ; k>=0 ; k-- )
			{
				if( k < my && f-j-k < mz )
					sparPartialSum( matrix, partialSum, j, k, f-j-k );
			}
		}
		// Compute kernel sums in fringe i
		f = i;
		for( j=0 ; j<=f ; j++ )
		{
			if( j < mx )
			for( k=f-j ; k>=0 ; k-- )
			{
				if( k < my && f-j-k < mz )
				{
					sparKernelSum( matrix, partialSum, kernelSum, j, k, f-j-k, ksx, ksy, ksz, target );
					count++;
				}
			}
		}
		// Clear partial sums in fringe i - thick - 3
		f = i - thick - 3;
		for( j=0 ; j<=f ; j++ )
		{
			if( j < mx )
			for( k=f-j ; k>=0 ; k-- )
			{
				if( k < my && f-j-k < mz )
					sparClearBlock( partialSum, j, k, f-j-k );
			}
		}
	}

	// Free partialSum matrix
	sparFreeCpp(partialSum);

	#ifdef VERBOSE
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("                                        ");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	#endif

	return kernelSum;
}

void sparMorphologySlow2( sparMatrix *matrix, char *op, int ksx, int ksy, int ksz, int *kernel )
{
	int i, j, k, n;
	int i2, j2, k2;
	int i3, j3, k3;
	sparType value, min, max, globalMin, globalMax;
	int nx, ny, nz, bs;

	nx = matrix->nx;
	ny = matrix->ny;
	nz = matrix->nz;
	bs = matrix->bs;

	// Compute the global max man min values to optimice erode/dilate
	globalMin = globalMax = sparGetCpp(matrix, 0, 0, 0);
	for( k=0 ; k<nz ; k++ )
	{
		for( j=0 ; j<ny ; j++ )
		{
			for( i=0 ; i<nx ; i++ )
			{
				value = sparGetCpp(matrix, i, j, k);
				if( value < globalMin )
				{
					globalMin = value;
				}
				if( value > globalMax )
				{
					globalMax = value;
				}
			}
		}
	}

	// Temporal matrix to store the result
	sparMatrix *out = sparInitCpp(nx, ny, nz, bs, 0);

	if( strcmp(op, "erode") == 0 )
	{
		for( k=0 ; k<nz ; k++ )
		{
			#ifdef VERBOSE
			printf("                                        ");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("Eroding: %.1f%c [RAM usage %.0fMB]", 100.0*(double)k/(double)nz, '%', ( sparMemoryCpp(matrix) + sparMemoryCpp(out) ) / 1024. / 1024.);
			fflush(stdout);
			#endif
			for( j=0 ; j<ny ; j++ )
			{
				for( i=0 ; i<nx ; i++ )
				{
					if( i < ksx || i + ksx > nx - 1 || j < ksy || j + ksy > ny - 1 || k < ksz || k + ksz > nz - 1  )
					{
						min = sparGetCpp(matrix, i, j, k);
						n = 0;
						if( min > globalMin && min > SPAR_NA )
						for( k2=-ksz ; k2<=ksz ; k2++ )
						{
							k3 = k + k2;
							// Periodic boundary
							if( matrix->pz )
							{
								if( k3 < 0 )
								{
									k3 = k3 + nz;
								}
								else if( k3 >= nz )
								{
									k3 = k3 - nz;
								}
							}
							for( j2=-ksy ; j2<=ksy ; j2++ )
							{
								j3 = j + j2;
								// Periodic boundary
								if( matrix->py )
								{
									if( j3 < 0 )
									{
										j3 = j3 + ny;
									}
									else if( j3 >= ny )
									{
										j3 = j3 - ny;
									}
								}
								for( i2=-ksx ; i2<=ksx ; i2++ )
								{
									// In kernel condition
									if( kernel[n] )
									{
										i3 = i + i2;
										// Periodic boundary
										if( matrix->px )
										{
											if( i3 < 0 )
											{
												i3 = i3 + nx;
											}
											else if( i3 >= nx )
											{
												i3 = i3 - nx;
											}
										}
										if( k3 >=0 && k3 < nz && j3 >= 0 && j3 < ny && i3 >= 0 && i3 < nx )
										{
											value = sparGetCpp(matrix, i3, j3, k3);
											if( value < min && value > SPAR_NA )
											{
												min = value;
												if( min == globalMin ) // Finish erode in matrix point
												{
													k2 = ksz + 1;
													j2 = ksy + 1;
													i2 = ksx + 1;
												}
											}
										}
									}
									n++;
								}
							}
						}
					}
					else
					{
						min = sparGetCpp(matrix, i, j, k);
						n = 0;
						if( min > globalMin && min > SPAR_NA )
						for( k2=-ksz ; k2<=ksz ; k2++ )
						{
							k3 = k + k2;
							for( j2=-ksy ; j2<=ksy ; j2++ )
							{
								j3 = j + j2;
								for( i2=-ksx ; i2<=ksx ; i2++ )
								{
									// In kernel condition
									if( kernel[n] )
									{
										i3 = i + i2;
										value = sparGetCpp(matrix, i3, j3, k3);
										if( value < min && value > SPAR_NA )
										{
											min = value;
											if( min == globalMin ) // Finish erode in matrix point
											{
												k2 = ksz + 1;
												j2 = ksy + 1;
												i2 = ksx + 1;
											}
										}
									}
									n++;
								}
							}
						}
					}
					sparSetCpp(out, i, j, k, min);
				}
			}
			// Erase initial matrix to free memory. With a periodic z axis the
			// first ksz slices are read again by the last ones, so they are kept.
			if( k >= ksz + 2 && !( matrix->pz && k - ksz - 2 < ksz ) )
			{
				for( j=0 ; j<ny ; j++ )
				{
					for( i=0 ; i<nx ; i++ )
					{
						sparSetCpp(matrix, i, j, k - ksz - 2, globalMin);
					}
				}
			}
		}
	}
	else if( strcmp(op, "dilate") == 0 )
	{
		for( k=0 ; k<nz ; k++ )
		{
			#ifdef VERBOSE
			printf("                                        ");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("Dilating: %.1f%c [RAM usage %.0fMB]", 100.0*(double)k/(double)nz, '%', ( sparMemoryCpp(matrix) + sparMemoryCpp(out) ) / 1024. / 1024.);
			fflush(stdout);
			#endif
			for( j=0 ; j<ny ; j++ )
			{
				for( i=0 ; i<nx ; i++ )
				{
					if( i < ksx || i + ksx > nx - 1 || j < ksy || j + ksy > ny - 1 || k < ksz || k + ksz > nz - 1  )
					{
						max = sparGetCpp(matrix, i, j, k);
						n = 0;
						if( max < globalMax && max > SPAR_NA )
						for( k2=-ksz ; k2<=ksz ; k2++ )
						{
							k3 = k + k2;
							// Periodic boundary
							if( matrix->pz )
							{
								if( k3 < 0 )
								{
									k3 = k3 + nz;
								}
								else if( k3 >= nz )
								{
									k3 = k3 - nz;
								}
							}
							for( j2=-ksy ; j2<=ksy ; j2++ )
							{
								j3 = j + j2;
								// Periodic boundary
								if( matrix->py )
								{
									if( j3 < 0 )
									{
										j3 = j3 + ny;
									}
									else if( j3 >= ny )
									{
										j3 = j3 - ny;
									}
								}
								for( i2=-ksx ; i2<=ksx ; i2++ )
								{
									// In kernel condition
									if( kernel[n] )
									{
										i3 = i + i2;
										// Periodic boundary
										if( matrix->px )
										{
											if( i3 < 0 )
											{
												i3 = i3 + nx;
											}
											else if( i3 >= nx )
											{
												i3 = i3 - nx;
											}
										}
										if( k3 >=0 && k3 < nz && j3 >= 0 && j3 < ny && i3 >= 0 && i3 < nx )
										{
											value = sparGetCpp(matrix, i3, j3, k3);
											if( value > max && value > SPAR_NA )
											{
												max = value;
												if( max == globalMax ) // Finish dilate in matrix point
												{
													k2 = ksz + 1;
													j2 = ksy + 1;
													i2 = ksx + 1;
												}
											}
										}
									}
									n++;
								}
							}
						}
					}
					else
					{
						max = sparGetCpp(matrix, i, j, k);
						n = 0;
						if( max < globalMax && max > SPAR_NA )
						for( k2=-ksz ; k2<=ksz ; k2++ )
						{
							k3 = k + k2;
							for( j2=-ksy ; j2<=ksy ; j2++ )
							{
								j3 = j + j2;
								for( i2=-ksx ; i2<=ksx ; i2++ )
								{
									// In kernel condition
									if( kernel[n] )
									{
										i3 = i + i2;
										value = sparGetCpp(matrix, i3, j3, k3);
										if( value > max && value > SPAR_NA )
										{
											max = value;
											if( max == globalMax ) // Finish dilate in matrix point
											{
												k2 = ksz + 1;
												j2 = ksy + 1;
												i2 = ksx + 1;
											}
										}
									}
									n++;
								}
							}
						}
					}
					sparSetCpp(out, i, j, k, max);
				}
			}
			// Erase initial matrix to free memory. With a periodic z axis the
			// first ksz slices are read again by the last ones, so they are kept.
			if( k >= ksz + 2 && !( matrix->pz && k - ksz - 2 < ksz ) )
			{
				for( j=0 ; j<ny ; j++ )
				{
					for( i=0 ; i<nx ; i++ )
					{
						sparSetCpp(matrix, i, j, k - ksz - 2, globalMax);
					}
				}
			}
		}
	}

	// Free the initial data
	j = matrix->mx * matrix->my * matrix->mz;
	for( i=0 ; i<j ; i++ )
	{
		if( matrix->blockData[i] != NULL )
		{
			free(matrix->blockData[i]);
		}
	}
	free(matrix->blockData);
	free(matrix->blockValue);

	// Asign values from temporal matrices
	matrix->blockValue = out->blockValue;
	matrix->blockData = out->blockData;

	// Free temporal matrix
	free(out);

	#ifdef VERBOSE
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("                                        ");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	#endif
}

// [[Rcpp::export]]
void sparMorphologySlow( SEXP xp, SEXP xop, int ksx, int ksy, int ksz, IntegerVector ker )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparMorphology error: NULL instance\n");
		return;
	}

	std::string op = Rcpp::as<std::string>(xop);

	if(!( ksx + ksy + ksz > 0 && ksx >= 0 && ksy >=0 && ksz >= 0 ))
	{
		REprintf("sparMorphology error: Generator dimensions must be positive\n");
		return;
	}

	int n;
	n = ( ksx * 2 + 1 ) * ( ksy * 2 + 1 ) * ( ksz * 2 + 1 );
	if( ker.size() != n )
	{
		REprintf("sparMorphology error: Wrong generator array size\n");
		return;
	}

	int *kernel;
	kernel = (int*) calloc( n, sizeof(int) );

	int i;
	for( i=0 ; i<n ; i++ )
	{
		kernel[i] = ker[i];
	}

	if( strcmp(op.c_str(), "erode") == 0 )
	{
		sparMorphologySlow2( matrix, (char*)"erode", ksx, ksy, ksz, kernel );
	}
	else if( strcmp(op.c_str(), "dilate") == 0 )
	{
		sparMorphologySlow2( matrix, (char*)"dilate", ksx, ksy, ksz, kernel );
	}
	else if( strcmp(op.c_str(), "open") == 0 )
	{
		sparMorphologySlow2( matrix, (char*)"erode", ksx, ksy, ksz, kernel );
		sparMorphologySlow2( matrix, (char*)"dilate", ksx, ksy, ksz, kernel );
	}
	else if( strcmp(op.c_str(), "close") == 0 )
	{
		sparMorphologySlow2( matrix, (char*)"dilate", ksx, ksy, ksz, kernel );
		sparMorphologySlow2( matrix, (char*)"erode", ksx, ksy, ksz, kernel );
	}
	else
	{
		REprintf("sparMorphology error: Unknown operation %s\n", op.c_str());
		return;
	}
}

void sparMorphology2( sparMatrix *matrix, char *op, int ksx, int ksy, int ksz, int *kernel )
{
	int i, j, k, n, ks;
	int i2, j2, k2;
	int i3, j3, k3;
	sparType min, max;
	int nx, ny, nz, bs;

	nx = matrix->nx;
	ny = matrix->ny;
	nz = matrix->nz;
	bs = matrix->bs;

	sparType one;
	one = (sparType)( 1.0 );
	sparType zero;
	zero = (sparType)( 0.0 );

	#ifdef VERBOSE
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("                                        ");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	#endif

	// Compute kernel sums
	sparMatrix* kernelSum = NULL;
	if( strcmp(op, "erode") == 0 )
	{
		kernelSum = sparKernelSum( matrix, ksx, ksy, ksz, one );
	}
	else if( strcmp(op, "dilate") == 0 )
	{
		kernelSum = sparKernelSum( matrix, ksx, ksy, ksz, zero );
	}
	// TODO Compute and clear kernelSum at the same

	// Kernel size
	ks = ( ksx * 2 + 1 ) * ( ksy * 2 + 1 ) * ( ksz * 2 + 1 );

	// Temporal matrix to store the result
	sparMatrix *out = sparInitCpp(nx, ny, nz, bs, 0);

	if( strcmp(op, "erode") == 0 )
	{
		for( k=0 ; k<nz ; k++ )
		{
			#ifdef VERBOSE
			printf("                                        ");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("Eroding: %.1f%c [RAM usage %.0fMB]", 100.0*(double)k/(double)nz, '%', ( sparMemoryCpp(matrix) + sparMemoryCpp(out) + sparMemoryCpp(kernelSum) ) / 1024. / 1024.);
			fflush(stdout);
			#endif
			for( j=0 ; j<ny ; j++ )
			{
				for( i=0 ; i<nx ; i++ )
				{
					// Don't use kernel sums near boundaries
					if( i < ksx || i + ksx > nx - 1 || j < ksy || j + ksy > ny - 1 || k < ksz || k + ksz > nz - 1  )
					{
						min = sparGetCpp(matrix, i, j, k);
						if( min == 1 )
						{
							n = 0;
							for( k2=-ksz ; k2<=ksz ; k2++ )
							{
								k3 = k + k2;
								// Periodic boundary
								if( matrix->pz )
								{
									if( k3 < 0 )
									{
										k3 = k3 + nz;
									}
									else if( k3 >= nz )
									{
										k3 = k3 - nz;
									}
								}
								for( j2=-ksy ; j2<=ksy ; j2++ )
								{
									j3 = j + j2;
									// Periodic boundary
									if( matrix->py )
									{
										if( j3 < 0 )
										{
											j3 = j3 + ny;
										}
										else if( j3 >= ny )
										{
											j3 = j3 - ny;
										}
									}
									for( i2=-ksx ; i2<=ksx ; i2++ )
									{
										// In kernel condition
										if( kernel[n] )
										{
											i3 = i + i2;
											// Periodic boundary
											if( matrix->px )
											{
												if( i3 < 0 )
												{
													i3 = i3 + nx;
												}
												else if( i3 >= nx )
												{
													i3 = i3 - nx;
												}
											}
											if( k3 >=0 && k3 < nz && j3 >= 0 && j3 < ny && i3 >= 0 && i3 < nx )
											{
												if( sparGetCpp(matrix, i3, j3, k3) == zero )
												{
													min = zero;
													k2 = ksz + 1;
													j2 = ksy + 1;
													i2 = ksx + 1;
												}
											}
										}
										n++;
									}
								}
							}
						}
					}
					else
					{
						min = sparGetCpp(matrix, i, j, k);
						if( min == 1 )
						{
							n = 0;
							if( sparGetCpp(kernelSum, i, j, k) < ks ) // Not all 1s, so check
							for( k2=-ksz ; k2<=ksz ; k2++ )
							{
								k3 = k + k2;
								for( j2=-ksy ; j2<=ksy ; j2++ )
								{
									j3 = j + j2;
									for( i2=-ksx ; i2<=ksx ; i2++ )
									{
										// In kernel condition
										if( kernel[n] )
										{
											i3 = i + i2;
											if( k3 >=0 && k3 < nz && j3 >= 0 && j3 < ny && i3 >= 0 && i3 < nx )
											{
												if( sparGetCpp(matrix, i3, j3, k3) == zero )
												{
													min = zero;
													k2 = ksz + 1;
													j2 = ksy + 1;
													i2 = ksx + 1;
												}
											}
										}
										n++;
									}
								}
							}
						}
					}
					sparSetCpp(out, i, j, k, min);
				}
			}
			// Clear initial matrix to free memory
			// With a periodic z axis the first ksz slices are read again by the last ones
			if( k >= ksz + 2 && !( matrix->pz && k - ksz - 2 < ksz ) )
			{
				for( j=0 ; j<ny ; j++ )
				{
					for( i=0 ; i<nx ; i++ )
					{
						sparSetCpp(matrix, i, j, k - ksz - 2, zero);
					}
				}
			}
		}
	}
	else if( strcmp(op, "dilate") == 0 )
	{
		for( k=0 ; k<nz ; k++ )
		{
			#ifdef VERBOSE
			printf("                                        ");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
			printf("Dilating: %.1f%c [RAM usage %.0fMB]", 100.0*(double)k/(double)nz, '%', ( sparMemoryCpp(matrix) + sparMemoryCpp(out) + sparMemoryCpp(kernelSum) ) / 1024. / 1024.);
			fflush(stdout);
			#endif
			for( j=0 ; j<ny ; j++ )
			{
				for( i=0 ; i<nx ; i++ )
				{
					// Don't use kernel sums near boundaries
					if( i < ksx || i + ksx > nx - 1 || j < ksy || j + ksy > ny - 1 || k < ksz || k + ksz > nz - 1  )
					{
						max = sparGetCpp(matrix, i, j, k);
						if( max == 0 )
						{
							n = 0;
							for( k2=-ksz ; k2<=ksz ; k2++ )
							{
								k3 = k + k2;
								// Periodic boundary
								if( matrix->pz )
								{
									if( k3 < 0 )
									{
										k3 = k3 + nz;
									}
									else if( k3 >= nz )
									{
										k3 = k3 - nz;
									}
								}
								for( j2=-ksy ; j2<=ksy ; j2++ )
								{
									j3 = j + j2;
									// Periodic boundary
									if( matrix->py )
									{
										if( j3 < 0 )
										{
											j3 = j3 + ny;
										}
										else if( j3 >= ny )
										{
											j3 = j3 - ny;
										}
									}
									for( i2=-ksx ; i2<=ksx ; i2++ )
									{
										// In kernel condition
										if( kernel[n] )
										{
											i3 = i + i2;
											// Periodic boundary
											if( matrix->px )
											{
												if( i3 < 0 )
												{
													i3 = i3 + nx;
												}
												else if( i3 >= nx )
												{
													i3 = i3 - nx;
												}
											}
											if( k3 >=0 && k3 < nz && j3 >= 0 && j3 < ny && i3 >= 0 && i3 < nx )
											{
												if( sparGetCpp(matrix, i3, j3, k3) == one )
												{
													max = one;
													k2 = ksz + 1;
													j2 = ksy + 1;
													i2 = ksx + 1;
												}
											}
										}
										n++;
									}
								}
							}
						}
					}
					else
					{
						max = sparGetCpp(matrix, i, j, k);
						if( max == 0 )
						{
							n = 0;
							if( sparGetCpp(kernelSum, i, j, k) > 0 ) // Not all 0s, so check
							for( k2=-ksz ; k2<=ksz ; k2++ )
							{
								k3 = k + k2;
								for( j2=-ksy ; j2<=ksy ; j2++ )
								{
									j3 = j + j2;
									for( i2=-ksx ; i2<=ksx ; i2++ )
									{
										// In kernel condition
										if( kernel[n] )
										{
											i3 = i + i2;
											if( k3 >=0 && k3 < nz && j3 >= 0 && j3 < ny && i3 >= 0 && i3 < nx )
											{
												if( sparGetCpp(matrix, i3, j3, k3) == one )
												{
													max = one;
													k2 = ksz + 1;
													j2 = ksy + 1;
													i2 = ksx + 1;
												}
											}
										}
										n++;
									}
								}
							}
						}
					}
					sparSetCpp(out, i, j, k, max);
				}
			}
			// Clear initial matrix to free memory
			// With a periodic z axis the first ksz slices are read again by the last ones
			if( k >= ksz + 2 && !( matrix->pz && k - ksz - 2 < ksz ) )
			{
				for( j=0 ; j<ny ; j++ )
				{
					for( i=0 ; i<nx ; i++ )
					{
						sparSetCpp(matrix, i, j, k - ksz - 2, one);
					}
				}
			}
		}
	}

	// Free the initial data
	j = matrix->mx * matrix->my * matrix->mz;
	for( i=0 ; i<j ; i++ )
	{
		if( matrix->blockData[i] != NULL )
		{
			free(matrix->blockData[i]);
		}
	}
	free(matrix->blockData);
	free(matrix->blockValue);

	// Asign values from temporal matrices
	matrix->blockValue = out->blockValue;
	matrix->blockData = out->blockData;

	// Free temporal matrix
	free(out);

	// Free kernel sum matrix
	sparFreeCpp(kernelSum);

	#ifdef VERBOSE
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("                                        ");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	#endif
}

// [[Rcpp::export]]
void sparMorphology( SEXP xp, SEXP xop, int ksx, int ksy, int ksz, IntegerVector ker )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparMorphology error: NULL instance\n");
		return;
	}

	std::string op = Rcpp::as<std::string>(xop);

	if(!( ksx + ksy + ksz > 0 && ksx >= 0 && ksy >=0 && ksz >= 0 ))
	{
		REprintf("sparMorphology error: Generator dimensions must be positive\n");
		return;
	}

	int n;
	n = ( ksx * 2 + 1 ) * ( ksy * 2 + 1 ) * ( ksz * 2 + 1 );
	if( ker.size() != n )
	{
		REprintf("sparMorphology error: Wrong generator array size\n");
		return;
	}

	// Switch to normal morphology for small kernel or not binary matrix
	if( ksx + ksy + ksz < 6 || sparNotBinary( matrix ) )
	{
		sparMorphologySlow( xp, xop, ksx, ksy, ksz, ker );
		return;
	}

	int *kernel;
	kernel = (int*) calloc( n, sizeof(int) );

	int i;
	for( i=0 ; i<n ; i++ )
	{
		kernel[i] = ker[i];
	}

	if( strcmp(op.c_str(), "erode") == 0 )
	{
		sparMorphology2( matrix, (char*)"erode", ksx, ksy, ksz, kernel );
	}
	else if( strcmp(op.c_str(), "dilate") == 0 )
	{
		sparMorphology2( matrix, (char*)"dilate", ksx, ksy, ksz, kernel );
	}
	else if( strcmp(op.c_str(), "open") == 0 )
	{
		sparMorphology2( matrix, (char*)"erode", ksx, ksy, ksz, kernel );
		sparMorphology2( matrix, (char*)"dilate", ksx, ksy, ksz, kernel );
	}
	else if( strcmp(op.c_str(), "close") == 0 )
	{
		sparMorphology2( matrix, (char*)"dilate", ksx, ksy, ksz, kernel );
		sparMorphology2( matrix, (char*)"erode", ksx, ksy, ksz, kernel );
	}
	else
	{
		REprintf("sparMorphology error: Unknown operation %s\n", op.c_str());
		return;
	}
}

void sparGrow( sparMatrix *matrix, int x, int y, int z, sparType id,
		int *size, int *x1, int *y1, int *z1, int *x2, int *y2, int *z2,
		int *x4, int *y4, int *z4 )
{
	int nx, ny, nz;
	int x3, y3, z3;
	sparList list;
	sparListItem *first, *last;
	int i;
	int *bx, *by, *bz;
	int *map;

	sparType one;
	one = (sparType)( 1.0 );

	// Center of mass
	double x5, y5, z5;
	x5 = 0.0;
	y5 = 0.0;
	z5 = 0.0;

	nx = matrix->nx;
	ny = matrix->ny;
	nz = matrix->nz;

	// 1D views to compute group boundaries
	bx = (int*) calloc( nx, sizeof(int) );
	by = (int*) calloc( ny, sizeof(int) );
	bz = (int*) calloc( nz, sizeof(int) );

	// 2D view
	map = (int*) calloc( nx * ny, sizeof(int) );

	// Create the first item of the list
	first = (sparListItem*) malloc( sizeof(sparListItem) );
	first->x = x;
	first->y = y;
	first->z = z;
	//first.prev = NULL;
	first->next = NULL;

	// Add the item to the list
	list.first = first;
	list.last  = first;
	list.size = 1;
	sparSetCpp(matrix, x, y, z, id);

	(*size) = 0;
	while( list.size > 0 )
	{
		// Process the first item
		x = list.first->x;
		y = list.first->y;
		z = list.first->z;

		// Increase the group size
		(*size)++;

		// Compute center of mass
		x5 = x5 + x;
		y5 = y5 + y;
		z5 = z5 + z;

		// Store 1D projection to compute boundaries
		bx[x] = 1;
		by[y] = 1;
		bz[z] = 1;

		// Store 2D projection
		map[ x + nx * y ]++;

		// Add not explored neighbors to the list (6)
		x3 = x;
		y3 = y;
		z3 = z - 1;
		if( matrix->pz )	// Periodic boundaries
		{
			if( z3 < 0 )
			{
				z3 = z3 + nz;
			}
		}
		if( z3 >= 0 && sparGetCpp(matrix, x3, y3, z3) == one )
		{
			last = (sparListItem*) malloc( sizeof(sparListItem) );
			last->x = x3;
			last->y = y3;
			last->z = z3;
			//last.prev = list.last;
			last->next = NULL;
			list.last->next = last;
			list.last = last;
			list.size++;
			sparSetCpp(matrix, x3, y3, z3, id);
		}
		x3 = x;
		y3 = y;
		z3 = z + 1;
		if( matrix->pz )	// Periodic boundaries
		{
			if( z3 >= nz )
			{
				z3 = z3 - nz;
			}
		}
		if( z3 < nz && sparGetCpp(matrix, x3, y3, z3) == one )
		{
			last = (sparListItem*) malloc( sizeof(sparListItem) );
			last->x = x3;
			last->y = y3;
			last->z = z3;
			//last.prev = list.last;
			last->next = NULL;
			list.last->next = last;
			list.last = last;
			list.size++;
			sparSetCpp(matrix, x3, y3, z3, id);
		}
		x3 = x;
		y3 = y - 1;
		z3 = z;
		if( matrix->py )	// Periodic boundaries
		{
			if( y3 < 0 )
			{
				y3 = y3 + ny;
			}
		}
		if( y3 >= 0 && sparGetCpp(matrix, x3, y3, z3) == one )
		{
			last = (sparListItem*) malloc( sizeof(sparListItem) );
			last->x = x3;
			last->y = y3;
			last->z = z3;
			//last.prev = list.last;
			last->next = NULL;
			list.last->next = last;
			list.last = last;
			list.size++;
			sparSetCpp(matrix, x3, y3, z3, id);
		}
		x3 = x;
		y3 = y + 1;
		z3 = z;
		if( matrix->py )	// Periodic boundaries
		{
			if( y3 >= ny )
			{
				y3 = y3 - ny;
			}
		}
		if( y3 < ny && sparGetCpp(matrix, x3, y3, z3) == one )
		{
			last = (sparListItem*) malloc( sizeof(sparListItem) );
			last->x = x3;
			last->y = y3;
			last->z = z3;
			//last.prev = list.last;
			last->next = NULL;
			list.last->next = last;
			list.last = last;
			list.size++;
			sparSetCpp(matrix, x3, y3, z3, id);
		}
		x3 = x - 1;
		y3 = y;
		z3 = z;
		if( matrix->px )	// Periodic boundaries
		{
			if( x3 < 0 )
			{
				x3 = x3 + nx;
			}
		}
		if( x3 >= 0 && sparGetCpp(matrix, x3, y3, z3) == one )
		{
			last = (sparListItem*) malloc( sizeof(sparListItem) );
			last->x = x3;
			last->y = y3;
			last->z = z3;
			//last.prev = list.last;
			last->next = NULL;
			list.last->next = last;
			list.last = last;
			list.size++;
			sparSetCpp(matrix, x3, y3, z3, id);
		}
		x3 = x + 1;
		y3 = y;
		z3 = z;
		if( matrix->px )	// Periodic boundaries
		{
			if( x3 >= nx )
			{
				x3 = x3 - nx;
			}
		}
		if( x3 < nx && sparGetCpp(matrix, x3, y3, z3) == one )
		{
			last = (sparListItem*) malloc( sizeof(sparListItem) );
			last->x = x3;
			last->y = y3;
			last->z = z3;
			//last.prev = list.last;
			last->next = NULL;
			list.last->next = last;
			list.last = last;
			list.size++;
			sparSetCpp(matrix, x3, y3, z3, id);
		}

		// Remove the first element of the list
		if( list.size == 1 )
		{
			free(list.first);
			list.size = 0;
		}
		else
		{
			first = list.first->next;
			//first.prev = NULL;
			free(list.first);
			list.first = first;
			list.size--;
		}

	}

	// Compute center of mass
	(*x4) = (int)( x5 / (double) (*size) );
	(*y4) = (int)( y5 / (double) (*size) );
	(*z4) = (int)( z5 / (double) (*size) );

	// Compute boundaries
	(*x1) = 0;
	(*x2) = nx - 1;
	if( matrix->px && bx[0] == 1 && bx[nx-1] == 1 )
	{
		for( i=0 ; i<nx ; i++ )
		{
			if( bx[i] == 0 )
			{
				(*x2) = i - 1;
				i = nx;
			}
		}
		for( i=nx-1 ; i>=0 ; i-- )
		{
			if( bx[i] == 0 )
			{
				(*x1) = i + 1;
				i = -1;
			}
		}
	}
	else
	{
		i = 0;
		while( bx[i] == 0 && i < nx )
		{
			i++;
		}
		(*x1) = i;
		while( bx[i] == 1 && i < nx )
		{
			i++;
		}
		(*x2) = i - 1;
	}

	(*y1) = 0;
	(*y2) = ny - 1;
	if( matrix->py && by[0] == 1 && by[ny-1] == 1 )
	{
		for( i=0 ; i<ny ; i++ )
		{
			if( by[i] == 0 )
			{
				(*y2) = i - 1;
				i = ny;
			}
		}
		for( i=ny-1 ; i>=0 ; i-- )
		{
			if( by[i] == 0 )
			{
				(*y1) = i + 1;
				i = -1;
			}
		}
	}
	else
	{
		i = 0;
		while( by[i] == 0 && i < ny )
		{
			i++;
		}
		(*y1) = i;
		while( by[i] == 1 && i < ny )
		{
			i++;
		}
		(*y2) = i - 1;
	}

	(*z1) = 0;
	(*z2) = nz - 1;
	if( matrix->pz && bz[0] == 1 && bz[nz-1] == 1 )
	{
		for( i=0 ; i<nz ; i++ )
		{
			if( bz[i] == 0 )
			{
				(*z2) = i - 1;
				i = nz;
			}
		}
		for( i=nz-1 ; i>=0 ; i-- )
		{
			if( bz[i] == 0 )
			{
				(*z1) = i + 1;
				i = -1;
			}
		}
	}
	else
	{
		i = 0;
		while( bz[i] == 0 && i < nz )
		{
			i++;
		}
		(*z1) = i;
		while( bz[i] == 1 && i < nz )
		{
			i++;
		}
		(*z2) = i - 1;
	}

	free(bx);
	free(by);
	free(bz);

	free(map);
}

// [[Rcpp::export]]
IntegerMatrix sparSegmentation( SEXP xp )
{
	Rcpp::XPtr< sparMatrix > xp2(xp);
	sparMatrix *matrix = xp2;

	if( matrix == NULL )
	{
		REprintf("sparSegmentation error: NULL instance\n");
		IntegerMatrix out( 0, 0 );
		return out;
	}

	int i, j, k;
	int *x1, *y1, *z1;
	int *x2, *y2, *z2;
	int *x3, *y3, *z3;
	int nx, ny, nz;
	int *size;
	sparType id;
	int iid;
	sparType value;

	sparType one;
	one = (sparType)( 1.0 );
	sparType zero;
	zero = (sparType)( 0.0 );

	nx = matrix->nx;
	ny = matrix->ny;
	nz = matrix->nz;

	size = (int*) calloc( 1, sizeof(int) );
	x1   = (int*) calloc( 1, sizeof(int) );
	y1   = (int*) calloc( 1, sizeof(int) );
	z1   = (int*) calloc( 1, sizeof(int) );
	x2   = (int*) calloc( 1, sizeof(int) );
	y2   = (int*) calloc( 1, sizeof(int) );
	z2   = (int*) calloc( 1, sizeof(int) );
	x3   = (int*) calloc( 1, sizeof(int) );
	y3   = (int*) calloc( 1, sizeof(int) );
	z3   = (int*) calloc( 1, sizeof(int) );

	// Check the matrix contains binary values
	if( sparNotBinary( matrix ) )
	{
		REprintf("sparAggregate error: Matrix must be binary\n");
		IntegerMatrix out( 0, 0 );
		return out;
	}

	// Search new groups and grow
	id = one;
	iid = 1;
	for( k=0 ; k<nz ; k++ )
	{
		#ifdef VERBOSE
		printf("                                        ");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("Segmenting: %.1f%c [RAM usage %.0fMB]", 100.0*(double)k/(double)nz, '%', sparMemoryCpp(matrix) / 1024. / 1024.);
		fflush(stdout);
		#endif
		for( j=0 ; j<ny ; j++ )
		{
			for( i=0 ; i<nx ; i++ )
			{
				// Not explored pixel (new group)
				if( sparGetCpp(matrix, i, j, k) == one )
				{
					sparGrow(matrix, i, j, k, -id, &(size[iid-1]), &(x1[iid-1]), &(y1[iid-1]), &(z1[iid-1]), &(x2[iid-1]), &(y2[iid-1]), &(z2[iid-1]), &(x3[iid-1]), &(y3[iid-1]), &(z3[iid-1]));
					id++;
					iid++;
					size = (int*) realloc( size, iid * sizeof(int) );
					x1   = (int*) realloc( x1,   iid * sizeof(int) );
					y1   = (int*) realloc( y1,   iid * sizeof(int) );
					z1   = (int*) realloc( z1,   iid * sizeof(int) );
					x2   = (int*) realloc( x2,   iid * sizeof(int) );
					y2   = (int*) realloc( y2,   iid * sizeof(int) );
					z2   = (int*) realloc( z2,   iid * sizeof(int) );
					x3   = (int*) realloc( x3,   iid * sizeof(int) );
					y3   = (int*) realloc( y3,   iid * sizeof(int) );
					z3   = (int*) realloc( z3,   iid * sizeof(int) );
					if( id == - SPAR_NA - one )
					{
						REprintf("sparAggregate error: Max group number reached\n");
						i = nx;
						j = ny;
						k = nz;
					}
				}
			}
		}
	}

	#ifdef VERBOSE
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("                                        ");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	#endif

	// Positivize group index
	for( k=0 ; k<nz ; k++ )
	{
		#ifdef VERBOSE
		printf("                                        ");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
		printf("Positivize: %.1f%c [RAM usage %.0fMB]", 100.0*(double)k/(double)nz, '%', sparMemoryCpp(matrix) / 1024. / 1024.);
		fflush(stdout);
		#endif
		for( j=0 ; j<ny ; j++ )
		{
			for( i=0 ; i<nx ; i++ )
			{
				value = sparGetCpp(matrix, i, j, k);
				if( value < zero && value > SPAR_NA )
				{
					sparSetCpp(matrix, i, j, k, -value);
				}
				else if( value > zero )
				{
					//REprintf("sparAggregate error: Point not explored found\n");
				}
			}
		}
	}

	#ifdef VERBOSE
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("                                        ");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	printf("\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");
	#endif

	IntegerMatrix out( iid - 1, 11 );
	for( i=1 ; i<iid ; i++ )
	{
		out( i-1, 0  ) = i;
		out( i-1, 1  ) = size[i-1];
		out( i-1, 2  ) =   x1[i-1];
		out( i-1, 3  ) =   y1[i-1];
		out( i-1, 4  ) =   z1[i-1];
		out( i-1, 5  ) =   x2[i-1];
		out( i-1, 6  ) =   y2[i-1];
		out( i-1, 7  ) =   z2[i-1];
		out( i-1, 8  ) =   x3[i-1];
		out( i-1, 9  ) =   y3[i-1];
		out( i-1, 10 ) =   z3[i-1];
	}

	free(size);
	free(x1);
	free(y1);
	free(z1);
	free(x2);
	free(y2);
	free(z2);
	free(x3);
	free(y3);
	free(z3);

	return out;
}

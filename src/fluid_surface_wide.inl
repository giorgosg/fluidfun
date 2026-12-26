// SPDX-License-Identifier: MIT
// The surface's loop over particles (fluid_surface.c), at the width of the file that includes it: adds each particle's
// blob to the corners of the strip it is in. Every width gives the same results, bit for bit, as each corner is added to
// in the particles' order.

// The most vectors of a row worked on at once
#define B2F_BLOB_VECTORS 8

// The rows of a blob count vectors wide, but for those skipped, which are in the strip under this one. Inline, for a loop
// of its own for each of the common counts.
B2_FORCE_INLINE void AddBlobRows( float* row, int stride, int rows, int count, const b2fFloatW* q, float y, int skipped, float inverse )
{
	const b2fFloatW zero = ZeroW(), scale = SplatW( B2F_BLOB_SCALE );
	for ( int r = 0; r < rows; ++r, row += stride )
	{
		float dy = y + (float)( skipped + r );
		const b2fFloatW a = SplatW( 1.0f - dy * dy * inverse );
		for ( int k = 0; k < count; ++k )
		{
			// Corners past the blob's edge get 0, those of the block after this one in the rows among them
			b2fFloatW w = MaxW( SubW( a, q[k] ), zero );
			StoreW( row + k * B2F_LANES, AddW( LoadW( row + k * B2F_LANES ), MulW( scale, MulW( w, w ) ) ) );
		}
	}
}

void B2F_WIDE( b2fAddBlobs )( const b2fBlob* blobs, const int* list, int count, const b2fSurfaceStrip* strip )
{
	const float lanes[8] = { 0.0f, 1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f };
	const b2fFloatW ramp = LoadW( lanes );
	const int stride = strip->stride;
	for ( int i = 0; i < count; ++i )
	{
		const b2fBlob* blob = blobs + list[i];
		int first = blob->row > strip->firstRow ? blob->row : strip->firstRow;
		int last = blob->row + blob->rows - 1, end = strip->firstRow + B2F_SURFACE_BLOCK;
		last = last < end ? last : end;
		int rows = last - first + 1, skipped = first - blob->row;

		int column = strip->columnOf[( blob->column >> B2F_SURFACE_SHIFT ) - strip->firstBlock] + ( blob->column & ( B2F_SURFACE_BLOCK - 1 ) );
		float* row = strip->planes + (size_t)strip->planeOf[blob->liquid] * strip->planeSize + (size_t)( first - strip->firstRow ) * stride + column;

		// Each offset is the blob's own plus a whole number, rounded once, so a corner that two strips share gets the same in
		// both, and at every width
		const b2fFloatW inverse = SplatW( blob->inverse ), x = SplatW( blob->x );
		int vectors = ( blob->columns + B2F_LANES - 1 ) / B2F_LANES;
		for ( int done = 0; done < vectors; done += B2F_BLOB_VECTORS )
		{
			b2fFloatW q[B2F_BLOB_VECTORS];
			int n = vectors - done < B2F_BLOB_VECTORS ? vectors - done : B2F_BLOB_VECTORS;
			for ( int k = 0; k < n; ++k )
			{
				b2fFloatW dx = AddW( x, AddW( SplatW( (float)( ( done + k ) * B2F_LANES ) ), ramp ) );
				q[k] = MulW( MulW( dx, dx ), inverse );
			}
			float* from = row + done * B2F_LANES;
			switch ( n )
			{
				case 1:
					AddBlobRows( from, stride, rows, 1, q, blob->y, skipped, blob->inverse );
					break;
				case 2:
					AddBlobRows( from, stride, rows, 2, q, blob->y, skipped, blob->inverse );
					break;
				default:
					AddBlobRows( from, stride, rows, n, q, blob->y, skipped, blob->inverse );
					break;
			}
		}
	}
}
#undef B2F_BLOB_VECTORS

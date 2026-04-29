//---------------------------------------------------------------------------
//
//  Time-stamp: $Date: 2000/05/26 03:11:18 $
//
// :File:       $RCSfile: HaltonSeq.h,v $
// :Purpose:    Halton Sequence Generator class.
//              Halton sequence is a type of quasirandom
//              sequence useful for integration.
//
// $Author: bmosko $
// $Revision: 1.1 $
//---------------------------------------------------------------------------

#ifndef   _HALTONSEQ_H_
#define   _HALTONSEQ_H_

#include  <vector>

class HaltonSeq
{
   protected:
      static const int MAX_DIM   = 20;
      static const int MAX_POWER = 60;
      static const int PRIME_BASE[MAX_DIM];

      const int                 _nDim;
      long                      _index;
      vector< vector<int> >     _digit;
      vector< vector<double> >  _rem;

   public:
      // CONSTRUCTORS / DESTRUCTORS

      // Two argument constructor
      // sets starting index and fixed dimension
      HaltonSeq( const int nDim = 1, const int index = 1 );

      // destructor
      ~HaltonSeq() { cout << "destruct HaltonSeq\n"; };

      // MUTATORS

      // Move sequence to selected index
      void moveToIndex(const int index);

      // Advance to next point in sequence
      void advance();

      // ACCESSORS

      // Get current point in sequence as vector
      void getPt( vector<double>& pt ) const;

      // Get selected coordinate of current point in sequence
      inline double getCoord(const int dim) const
      { return (_digit[dim][0] + _rem[dim][0])/PRIME_BASE[dim]; };

      // Get current index in sequence
      int getIndex() const { return _index; } ;
};

#endif  //  _HALTONSEQ_H_

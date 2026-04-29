//---------------------------------------------------------------------------
//
//  Time-stamp: $Date: 2000/05/26 03:11:18 $
//
// :File:       $RCSfile: HaltonSeq.cc,v $
// :Purpose:    Implementation of Halton Sequence Generator class.
//              Halton sequence is a type of quasirandom
//              sequence useful for integration.
//
// $Author: bmosko $
// $Revision: 1.1 $
//---------------------------------------------------------------------------

#ifndef   _HALTONSEQ_CC_
#define   _HALTONSEQ_CC_

#include <iostream>
#include "HaltonSeq.h"

// STATIC INITIALIZERS

const int HaltonSeq::PRIME_BASE[MAX_DIM] =
                    {   2,   3,   5,   7,  11,  13,  17,  19,  23,  29,
                       31,  37,  41,  43,  47,  53,  59,  61,  67,  71  };

// CONSTRUCTORS / DESTRUCTORS

// Two argument constructor
// sets starting index and fixed dimension
HaltonSeq::HaltonSeq(const int nDim, const int index )
                    : _nDim(nDim), _index(index),
                      _digit(nDim), _rem(nDim)
{
   // allocate storage
   for (int i = 0; i < nDim; i++)
   {
      _digit[i].resize(MAX_POWER+1);
      _rem[i].resize(MAX_POWER+1);
   }
   // cout << "allocated\n";
   // move sequence to selected index
   moveToIndex(_index);
};

// MUTATORS

// Move sequence to given index location
void HaltonSeq::moveToIndex(const int index)
{
   _index = index;
   int base;
   int nRemaining;
   int powCount;
   for (int jDim = 0; jDim < _nDim; jDim++)
   {
      int base = PRIME_BASE[jDim];
      int nRemaining = index > 0 ? index : 0;

      // Invert digits in base
      int powCount = 0;
      while (nRemaining >= base)
      {
         // cout << "powCount, nRemaining = " << powCount
         //      << " " << nRemaining << endl;
         _digit[jDim][powCount++] = nRemaining%base;
         nRemaining /= base;
      }
      _digit[jDim][powCount]= nRemaining;
      for (int i = powCount+1; i < MAX_POWER+1; i++)
      {
         _digit[jDim][i]= 0;
      }

      // Compute remainders
      _rem[jDim][MAX_POWER]= 0.0;
      for (int i = MAX_POWER; i > 0; i--)
      {
         _rem[jDim][i-1] = (_digit[jDim][i] + _rem[jDim][i]) / base;
      }
   }
};

// Advance to next location in sequence
void HaltonSeq::advance()
{
   int jDig;
   int base;
   double invBase;
   // advance each dimension
   for (int jDim = 0; jDim < _nDim; jDim++)
   {
      // increment lowest expansion digit
      _digit[jDim][0]++;
      // handle rollovers
      jDig = 0;
      base = PRIME_BASE[jDim];
      while (_digit[jDim][jDig] == base)
      {
         // rollover current digit
         _digit[jDim][jDig] = 0;
         // move up to next digit
         jDig++;
         // check for overflow
         if (jDig == MAX_POWER + 1)
         {
            cerr << "overflow - out of digits!!\n";
            exit(-1);
         }
         // increment next digit
         _digit[jDim][jDig]++;
      }
      // update remainders (if any rollovers)
      if (jDig > 0)
      {
         invBase = 1.0 / PRIME_BASE[jDim];
         _rem[jDim][jDig-1] = invBase*(_digit[jDim][jDig] + _rem[jDim][jDig]);
         for (int jPow = jDig-1; jPow >= 0; jPow--)
         {
            _rem[jDim][jPow-1] = invBase * _rem[jDim][jPow];
         }
      }
   }
   // advance index
   _index++;
}

// ACCESSORS

// Get current point in sequence as vector
void HaltonSeq::getPt(vector<double>& pt) const
{
   pt.clear();
   for (int jDim = 0; jDim < _nDim; jDim++)
   {
      pt.push_back(getCoord(jDim));
   }
}

#endif  //  _HALTONSEQ_CC_

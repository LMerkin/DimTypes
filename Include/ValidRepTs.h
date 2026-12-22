// vim:ts=2:et
//===========================================================================//
//                       "DimTypes/ValidRepTs.h":                            //
//===========================================================================//
#pragma  once
#include <type_traits>
#include <complex>

namespace DimTypes
{
  //-------------------------------------------------------------------------//
  // "IsComplex" Predicate:                                                  //
  //-------------------------------------------------------------------------//
  template<typename F>
  constexpr inline bool IsComplexImpl                  = false;

  template<typename F>
  constexpr inline bool IsComplexImpl<std::complex<F>> = true;

  template<typename F>
  constexpr inline bool IsComplex = IsComplexImpl<std::remove_cvref_t<F>>;

  //-------------------------------------------------------------------------//
  // "IsUnQualified" Predicate:                                              //
  //-------------------------------------------------------------------------//
  template<typename R>
  constexpr inline bool IsUnQualified = std::same_as<R, std::remove_cvref_t<R>>;

  //-------------------------------------------------------------------------//
  // "IsValidDimQRepT" Predicate and "[Real]DimQRepT" Concepts:              //
  //-------------------------------------------------------------------------//
  // The Category of Types "R" which can serve as "RepT"s in "DimQ"s, implemen-
  // ted via the following predicate.
  // NB: This predicate can be further EXTENDED (unlike Concepts)  by partial
  // specialization!
  //
  template<typename R>
  constexpr inline bool IsValidDimQRepT =
    std::is_floating_point_v<R>;

  template<typename R>
  constexpr inline bool IsValidDimQRepT<std::complex<R>> =
    std::is_floating_point_v<R>;

  // Then the Concept (rather than a Predicate) for valid "DimQ" RepTypes:
  template<typename R>
  concept DimQRepT     = IsUnQualified<R> && IsValidDimQRepT<R>;

  // "RealDimQRepT" Concept:
  template<typename R>
  concept RealDimQRepT = !IsComplex<R>  && DimQRepT<R>;

  //-------------------------------------------------------------------------//
  // Conversions of RepTypes (NB: again as Concepts):                        //
  //-------------------------------------------------------------------------//
  template<typename From, typename To>
  concept DimQRepConv =
    DimQRepT<From> &&
    DimQRepT<To>   &&
    std::is_constructible_v<To, From const&>;

  // And similar for Real RepTypes:
  template<typename From, typename To>
  concept RealDimQRepConv =
    RealDimQRepT<From> &&
    RealDimQRepT<To>   &&
    DimQRepConv<From, To>;
}
// End namespace DimTypes

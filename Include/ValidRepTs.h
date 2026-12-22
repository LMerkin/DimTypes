// vim:ts=2:et
//===========================================================================//
//                       "DimTypes/ValidRepTs.h":                            //
//===========================================================================//
#pragma  once
#include <type_traits>
#include <complex>

namespace DimTypes
{
  //=========================================================================//
  // Representation Types:                                                   //
  //=========================================================================//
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

  // "UnQualified": Required in the following:
  template<typename R>
  concept UnQualified = std::same_as<R, std::remove_cvref_t<R>>;

  // Then the Concept (rather than a Predicate) for valid "DimQ" RepTypes:
  template<typename R>
  concept DimQRepT    = UnQualified<R> && IsValidDimQRepT<R>;

  // Conversions of RepTypes (NB: again as a Concept):
  template<typename From, typename To>
  concept DimQRepConv =
    DimQRepT<From> &&
    DimQRepT<To>   &&
    std::is_constructible_v<To, From const&>;
}
// End namespace DimTypes


#ifndef BED_T_H
#define BED_T_H

#include <string>
#include <iostream>

 struct bed_t  {

	std::string chr;
	int start;
	int end;
	std::string info;
	float gc;
  float map;

	/**
	 * Compare records using their deterministic genomic ordering.
	 *
	 * :param x: Observed count-like values in the numerical calculation.
	 * :type x: const bed_t&
	 *
	 * :returns: True when the condition described above holds; otherwise false.
	 * :rtype: bool
	 */
	bool operator<(const bed_t& x) const {
		return (chr < x.chr);
	}
	/**
	 * Compare records using the ordering required by their genomic fields.
	 *
	 * :param lhs: Lhs supplied to this operation.
	 * :type lhs: const bed_t&
	 * :param rhs: Rhs supplied to this operation.
	 * :type rhs: const bed_t&
	 *
	 * :returns: True when the condition described above holds; otherwise false.
	 * :rtype: bool
	 */
	inline bool comp(const bed_t& lhs, const bed_t& rhs){
	  return std::tie(lhs.chr, lhs.start, lhs.end, lhs.info, lhs.gc, lhs.map) < std::tie(rhs.chr, rhs.start, rhs.end, rhs.info, rhs.gc, rhs.map);
	}
 };

#endif

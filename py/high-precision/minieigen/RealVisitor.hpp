/*************************************************************************
*  2025      Janek Kozicki                                               *
*                                                                        *
*  This program is free software; it is licensed under the terms of the  *
*  GNU General Public License v2 or later. See file LICENSE for details. *
*************************************************************************/

#pragma once
#include "common.hpp"

#include <lib/base/LoggingUtils.hpp>
CREATE_CPP_LOCAL_LOGGER("RealVisitor.hpp"); // we can do this even though it's a .hpp file, because this file is included only once in _ExposeMathReal.cpp (and could be moved there)

template <typename RealT, int Level = ::yade::math::levelOfRealHP<RealT>>
class RealVisitor : public py::def_visitor<RealVisitor<RealT>> {

public:
	template <class PyClass> void visit(PyClass& cl) const
	{
		cl.def("__init__", py::make_constructor(&RealVisitor::fromObj, py::default_call_policies(), (py::arg("obj")))) // mpmath support
		        .def("__init__", py::make_constructor(&RealVisitor::fromDouble, py::default_call_policies(), (py::arg("d"))))
		        .def("__init__", py::make_constructor(&RealVisitor::fromInt, py::default_call_policies(), (py::arg("i"))))
		        .def("__init__", py::make_constructor(&RealVisitor::fromString, py::default_call_policies(), (py::arg("str"))))
		        .def_pickle(RealPickle())
		        // operators
		        .def(py::self            +  py::self)
		        .def(py::self            +  py::other<int>()   )
		        .def(py::self            +  py::other<double>())
		        .def(py::other<int>()    +  py::self)
		        .def(py::other<double>() +  py::self)
		        .def(py::self            += py::self)
		        .def(py::self            += py::other<int>()   )
		        .def(py::self            += py::other<double>())
		        .def(py::self            -  py::self)
		        .def(py::self            -  py::other<int>()   )
		        .def(py::self            -  py::other<double>())
		        .def(py::other<int>()    -  py::self)
		        .def(py::other<double>() -  py::self)
		        .def(py::self            -= py::self)
		        .def(py::self            -= py::other<int>()   )
		        .def(py::self            -= py::other<double>())
		        .def(py::self            *  py::self)
		        .def(py::self            *  py::other<int>()   )
		        .def(py::self            *  py::other<double>())
		        .def(py::other<int>()    *  py::self)
		        .def(py::other<double>() *  py::self)
		        .def(py::self            *= py::self)
		        .def(py::self            *= py::other<int>()   )
		        .def(py::self            *= py::other<double>())
		        .def(py::self            /  py::self)
		        .def(py::self            /  py::other<int>()   )
		        .def(py::self            /  py::other<double>())
		        .def(py::other<int>()    /  py::self)
		        .def(py::other<double>() /  py::self)
		        .def(py::self            /= py::self)
		        .def(py::self            /= py::other<int>()   )
		        .def(py::self            /= py::other<double>())
		        .def(py::self            <  py::self)
		        .def(py::self            <  py::other<int>()   )
		        .def(py::self            <  py::other<double>())
		        .def(py::other<int>()    <  py::self)
		        .def(py::other<double>() <  py::self)
		        .def(py::self            >  py::self)
		        .def(py::self            >  py::other<int>()   )
		        .def(py::self            >  py::other<double>())
		        .def(py::other<int>()    >  py::self)
		        .def(py::other<double>() >  py::self)
		        .def(py::self            <= py::self)
		        .def(py::self            <= py::other<int>()   )
		        .def(py::self            <= py::other<double>())
		        .def(py::other<int>()    <= py::self)
		        .def(py::other<double>() <= py::self)
		        .def(py::self            >= py::self)
		        .def(py::self            >= py::other<int>()   )
		        .def(py::self            >= py::other<double>())
		        .def(py::other<int>()    >= py::self)
		        .def(py::other<double>() >= py::self)
		        .def(py::self            == py::other<int>()   )
		        .def(py::self            == py::other<double>())
		        .def(py::other<int>()    == py::self)
		        .def(py::other<double>() == py::self)
		        .def(py::self            != py::other<int>()   )
		        .def(py::self            != py::other<double>())
		        .def(py::other<int>()    != py::self)
		        .def(py::other<double>() != py::self)
		        .def("__eq__", &RealVisitor::__eq__)
		        .def("__ne__", &RealVisitor::__ne__)
		        // specials
		        .add_property("real", &RealVisitor::real)
		        .add_property("imag", &RealVisitor::imag)
		        .def("__pow__", &RealVisitor::__powInt__)
		        .def("__pow__", &RealVisitor::__powReal__)
		        .def("sqrt", &RealVisitor::__sqrt__)
			.def("__mod__", &RealVisitor::__mod__)
			.def("__round__", &RealVisitor::__round__)
			.def("__round__", &RealVisitor::__roundNdigits__)
		        .def("__pos__", &RealVisitor::__pos__)
		        .def("__neg__", &RealVisitor::__neg__)
		        .def("__abs__", &RealVisitor::__abs__)
			.def("__float__", &RealVisitor::toFloat)
			.def("__int__", &RealVisitor::toInt)
		        .def("__str__", &RealVisitor::__str__)
		        .def("__repr__", &RealVisitor::__repr__)
		        .add_property("_mpf_", &RealVisitor::_mpf_);
	}

private:
	static RealT* fromObj(const py::object& obj) // mpmath support
	{
		RealT* ret = new RealT(::yade::math::fromStringRealHP<RealT>(py::extract<std::string>(obj.attr("__str__")())));

		static thread_local bool first=true;
		if(first) {
		//	std::cerr << "Warning: attempting to initialise Real from boost::python::object type. This is the *slowest* construction method!\n";
		//	std::cerr << "Try to use yade.math.Real(" << ::yade::minieigenHP::numToStringHP(*ret) << ") directly instead.\n";
			//first = false;
		}

		return ret;
	}
	static RealT* fromString(const std::string& str)
	{
		//std::cerr << "Warning: converting from string \"" << str << "\" ! But working with yade.math.Real(…) is faster.\n";
		RealT* ret = new RealT(::yade::math::fromStringRealHP<RealT, Level>(str));
		return ret;
	}
	static RealT* fromDouble(const double& d)
	{
		RealT* ret = new RealT(d);

		static thread_local bool first=true;
		if(first) {
		//	std::cerr << "Warning: initialising Real high precision type with python float type " << d << " which has smaller precision.\n";
		//	std::cerr << "The last digits of " << ::yade::minieigenHP::numToStringHP(*ret) << " are incorrect! To avoid this problem use a string argument instead.\n";
			//first = false;
		}

		return ret;
	}
	static RealT* fromInt(const int& i)
	{
		//std::cerr << "Warning: converting from int \"" << i << "\"\n";
		RealT* ret = new RealT(i);
		return ret;
	}

	struct RealPickle : py::pickle_suite {
		static py::tuple getinitargs(const RealT& x) { return py::make_tuple(x); }
	};
	static bool       __eq__(const RealT& u, const RealT& v) { return u == v; }
	static bool       __ne__(const RealT& u, const RealT& v) { return !__eq__(u, v); }
	static RealT      real(const RealT& a)
	{
		return a;
	}
	static RealT      imag(const RealT&)
	{
		return 0;
	}
	static RealT      __powInt__(const RealT& a, const int& i)
	{
		return ::yade::math::pow(a, i);
	}
	static RealT      __powReal__(const RealT& a, const RealT& b)
	{
		return ::yade::math::pow(a, b);
	}
	static RealT      __sqrt__(const RealT& a)
	{
		return ::yade::math::sqrt(a);
	}
	static RealT      __mod__(const RealT& a, const RealT& b)
	{
		return ::yade::math::fmod(a, b);
	}
	static RealT      __round__(const RealT& a)
	{
		return ::yade::math::rint(a);
	}
	static RealT      __roundNdigits__(const RealT& a, const int& p)
	{
		RealT mult = ::yade::math::pow(RealT(10), RealT(p));
		return ::yade::math::rint(a * mult)/mult;
	}
	static RealT      __pos__(const RealT& a)
	{
		return +a;
	}
	static RealT      __neg__(const RealT& a)
	{
		return -a;
	}
	static RealT      __abs__(const RealT& a)
	{
		return ::yade::math::abs(a);
	}
	static double      toFloat(const RealT& a)
	{

		static thread_local bool first=true;
		if(first) {
		//	std::cerr << "Warning: converting " << ::yade::minieigenHP::numToStringHP(a) << " to python float and losing precision! Try to work with yade.math.Real(…) instead.\n";
			//first = false;
		}

		return static_cast<double>(a);
	}
	static long int      toInt(const RealT& a)
	{

		static thread_local bool first=true;
		if(first) {
		//	std::cerr << "Warning: converting " << ::yade::minieigenHP::numToStringHP(a) << " to python int and losing fractional part! Try to work with yade.math.Real(…) instead.\n";
			//first = false;
		}

		return static_cast<long int>(a);
	}

	static std::string __str__(const py::object& obj)
	{
		const RealT self = py::extract<RealT>(obj)();
		return ::yade::math::toStringHP(self);
	}
	static std::string __repr__(const py::object& obj)
	{
		const RealT self = py::extract<RealT>(obj)();
		return std::string(object_class_name(obj) + "(") + ::yade::minieigenHP::numToStringHP(self) + ")";
	}
	static py::tuple _mpf_(const py::object& obj)
	{
		const RealT val = py::extract<RealT>(obj)();

		static thread_local bool first=true;
		if(first) {
		//	std::cerr << "Warning: converting " << ::yade::minieigenHP::numToStringHP(val) << " to python mpmath! But working with yade.math.Real(…) is faster.\n";
			first = false;
		}

		py::object mpmath = prepareMpmath<RealT>::work();
		if (yade::math::isnan(val)) { // mpmath does not tolerate '-nan' values. So any NaN will be a "nan".
			py::object result = mpmath.attr("mpf")("nan");
			return py::extract<py::tuple>(result.attr("_mpf_"));
		} else { // other numbers are normally converted
			py::object result = mpmath.attr("mpf")(::yade::math::toStringHP<RealT>(val));
			return py::extract<py::tuple>(result.attr("_mpf_"));
		}
	}
};

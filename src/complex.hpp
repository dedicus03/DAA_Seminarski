#ifndef COMPLEX_HPP
#define COMPLEX_HPP

#include <iostream>

class Complex {
public:
    Complex(double real = 0.0, double imaginary = 0.0)
        : _real(real), _imaginary(imaginary) {}

    inline double real_part() const { return _real; }
    inline double imaginary_part() const { return _imaginary; }
    inline void set_real_part(double real) { _real = real; }
    inline void set_imaginary_part(double imaginary) { _imaginary = imaginary; }
    inline double magnitude_squared() const { return _real * _real + _imaginary * _imaginary; }
    double magnitude() const;

    inline Complex operator+(const Complex& z) const {
        return Complex(_real + z._real, _imaginary + z._imaginary);
    }

    inline Complex operator-(const Complex& z) const {
        return Complex(_real - z._real, _imaginary - z._imaginary);
    }

    inline Complex operator*(const Complex& z) const {
        return Complex(
            _real * z._real - _imaginary * z._imaginary,
            _real * z._imaginary + _imaginary * z._real
        );
    }

    Complex operator/(const Complex& z) const;

    inline Complex conjugate() const {
        return Complex(_real, -_imaginary);
    }

    inline bool operator==(const Complex& z) const {
        return _real == z._real && _imaginary == z._imaginary;
    }

    bool operator<(const Complex& z) const;

    Complex exp() const;

private:
    double _real;
    double _imaginary;
};

std::ostream& operator<<(std::ostream& output, const Complex& z);
std::istream& operator>>(std::istream& input, Complex& z);

#endif

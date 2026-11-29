#include "complex.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

double Complex::magnitude() const {
    return std::sqrt(_real * _real + _imaginary * _imaginary);
}

Complex Complex::operator/(const Complex& z) const {
    double denom = z._real * z._real + z._imaginary * z._imaginary;
    if (denom == 0.0) {
        throw std::runtime_error("Division by zero");
    }

    Complex num = (*this) * z.conjugate();
    return Complex(num._real / denom, num._imaginary / denom);
}

bool Complex::operator<(const Complex& z) const {
    return this->magnitude_squared() < z.magnitude_squared();
}

Complex Complex::exp() const {
    double e = std::exp(_real);
    return Complex(
        e * std::cos(_imaginary),
        e * std::sin(_imaginary)
    );
}

std::ostream& operator<<(std::ostream& output, const Complex& z) {
    output << z.real_part();
    if (z.imaginary_part() >= 0) {
        output << "+" << z.imaginary_part() << "i";
    } else {
        output << z.imaginary_part() << "i";
    }
    return output;
}

std::istream& operator>>(std::istream& input, Complex& z) {
    double real = 0.0, imaginary = 0.0;
    input >> real >> imaginary;
    z.set_real_part(real);
    z.set_imaginary_part(imaginary);
    return input;
}

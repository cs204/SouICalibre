#include"MatrixIO.h"

using Matrix = Numeric_lib::Matrix<double, 2>;
using Vector = Numeric_lib::Matrix<double, 1>;
using Numeric_lib::scale_and_add;
using Numeric_lib::dot_product;
using Numeric_lib::Index;

struct Elim_failure { };

struct Back_subst_failure{
	public:
		Index i;
};

void classical_elimination(Matrix &A, Vector &b)
{
	const Index n = A.dim1();
	for (Index i = 0; i < n - 1; ++i) {
		const double pivot = A(i, i);
		if (pivot == 0) throw Elim_failure();
		for (Index j = i + 1; j < n; ++j) {
			const double mult = A(j, i) / pivot;
			for (Index k = i; k < n; ++k)
    A(j, k) -= mult * A(i, k);
			b(j) -= mult * b(i);
		}
	}
}
Vector back_substitution(const Matrix& A, const Vector& b)
{
	const Index n = A.dim1();
	Vector x(n);
	for (int i = n - 1; i >= 0; --i) {
		double s = b(i);
		for (Index j = i + 1; j < n; ++j)
			s -= A(i, j) * x(j);
		if (A(i, i) == 0) throw Back_subst_failure{(Index)i};
		x(i) = s / A(i, i);
	}
	return x;
}

Vector classical_gaussian_elimination(Matrix A, Vector b)
{
	classical_elimination(A, b);
	return back_substitution(A, b);
}

int main()
{
	Matrix A(3, 3);
	Vector b(3);
	Vector r(3);
	A(0, 0) = 1; A(0, 1) = 4; A(0, 2) = 3;
	A(1, 0) = 3; A(1, 1) = 2; A(1, 2) = 1;
	A(2, 0) = 4; A(2, 1) = 2; A(2, 2) = 3;
	b(0) = 17; b(1) = 13; b(2) = 17;

	r = classical_gaussian_elimination(A, b);
	std::cout << r << std::endl;
}

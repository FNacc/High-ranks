from dataclasses import dataclass
from pathlib import Path

from sage.all import EllipticCurve, QQ, ZZ, lcm, matrix

from fibrations.verify import K, R, t, read_fibration, section_coordinates


@dataclass
class Family:
    name: str
    A: object
    B: object
    sections: list
    gram: object

    @classmethod
    def load(cls, path):
        path = Path(path)
        data = read_fibration(path)
        if "A" not in data or "B" not in data:
            raise ValueError(f"{path}: expected Weierstrass coefficients A and B")
        a, b = (R(list(map(QQ, data[key]))) for key in ("A", "B"))
        if a.degree() > 8 or b.degree() > 12:
            raise ValueError("The Weierstrass model requires deg A <= 8 and deg B <= 12")
        if not 4*a**3 + 27*b**2:
            raise ValueError("The generic Weierstrass equation is singular")
        den = lcm(a.denominator(), b.denominator())

        sections = [
            (x*den**2, y*den**3)
            for x, y in map(section_coordinates, data.get("sections", []))
        ]
        gram = matrix(ZZ, data.get("height_pairing", []))
        return cls(data.get("name", path.stem), a*den**4, b*den**6, sections, gram)

    def specialized(self, a, b):
        def evaluate(poly, degree):
            return sum(int(c) * a**i * b**(degree-i) for i, c in enumerate(poly.list()))
        return evaluate(self.A, 8), evaluate(self.B, 12)

    def section_points(self):
        if len(self.sections) not in (16, 17):
            raise ValueError("The current quadratic construction expects 16 or 17 sections")
        if self.gram.nrows() != len(self.sections) or not self.gram.is_symmetric():
            raise ValueError("The height pairing must be symmetric and match the section basis")
        if any(diagonal % 2 for diagonal in self.gram.diagonal()) or not self.gram.is_positive_definite():
            raise ValueError("The height pairing must be even and positive definite")
        curve = EllipticCurve(K, [self.A, self.B])
        return [curve(*point) for point in self.sections]

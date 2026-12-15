"""The three families come from elliptic fibrations on the varying K3 surfaces
of determinant 552. Each fibration has 15 rational sections. Substituting
z = f(t) splits the indicated bisections and gives four more independent
sections. The degrees of the maps to the j line identify the three families.

The two fibrations are in fibration_1.json (fibre of type I_3) and fibration_2.json
(fibre of type IV). construct_288.py recovers the graph of degree 288 and
check_392_478.py checks the other two graphs.

In Sage, use sage_family(degree) for the curve and its 19 sections over Q(t).
"""

if __package__:
    from .verify import read_families, read_model, verify
else:
    from verify import read_families, read_model, verify


# Each graph gives the numerator and denominator of z, with coefficients
# in ascending order of powers of t. For degree 288, put u = t^2 to write
# z = (1 - u)*(7*u^5 - 149*u^4 + 1470*u^3 - 482*u^2 + 187*u - 9).
SOURCES = {
    288: {
        "fibration": "The fibration with a fibre of type I_3",
        "graph": ((-9, 0, 196, 0, -669, 0, 1952, 0, -1619, 0, 156, 0, -7), (1,)),
        "split_bisections": 16,
    },
    392: {
        "fibration": "The fibration with a fibre of type IV",
        "graph": (
            (
                '-2310594928272', '1495250761266279', '-207556856447273415',
                '-240275197797934284', '2928706915192500792', '3031150987657079397',
                '-12214492986722755253', '-10934359243667961114', '16123148574642570086',
                '8268802703625148975', '-12921346691071996239', '1681962997096674392',
                '2568495038347312804', '-10602094145658979179', '11929842148759528667',
                '-7125797652516526862', '3524846287815127626', '-1458211852626329635',
                '569602873492260867', '-292383507542925132', '156371117924048976',
                '-62555082396252489', '17258525081218521', '-2615494843164150',
                '-312713112465126', '399949126312077', '-124091815177197', '2351355744384',
                '5640087673620', '-1643029036209', '242176069377', '13229692254', '258280326',
            ),
            (
                '129140163', '-3099363912', '26846804997', '-83338451856', '-115958300436',
                '1242270972432', '-1757817635004', '-2515994749008', '7361075384442',
                '-5697319617792', '4297430684934', '-2075655490992', '755919552636',
                '-243127880208', '84428968788', '-26861153904', '5447801691', '-573956280',
                '23914845',
            ),
        ),
        "split_bisections": 7,
    },
    478: {
        "fibration": "The fibration with a fibre of type IV",
        "graph": (
            (
                '770198309424', '-497667642819075', '68694654887692632', '144996097455894447',
                '-329334724384886284', '3390190955576356180', '-21179751446718882472',
                '8466320498823292308', '-35016364811951207368', '-114778078447922371496',
                '142013691519295478584', '181553463367003501120', '-50934148112360746808',
                '-291498941365147285388', '165446812216392310840', '-108887310690482125100',
                '330771868841542792376', '-412166618311126464534', '375296494771506429320',
                '-278719202621274618362', '136845489637631883440', '-43298639973659111652',
                '6666800959189893384', '2066451393089708316', '-1466910529713039960',
                '311138633301577200', '-8112107944262808', '-32853618065271240',
                '21023860710390264', '-7644579712948836', '2587798282462056', '-600312343165956',
                '54594615065400', '-114365571759', '-1454022576000', '248767000659',
                '39775170204',
            ),
            (
                '-43046721', '990074583', '-8288885277', '24962315211', '69262174089',
                '-1083815992431', '6610240127853', '-26479372535451', '71599008385206',
                '-141033656336346', '204395387680062', '-190722773364786', '190722773364786',
                '-204395387680062', '141033656336346', '-71599008385206', '26479372535451',
                '-6610240127853', '1083815992431', '-69262174089', '-24962315211', '8288885277',
                '-990074583', '43046721',
            ),
        ),
        "split_bisections": 9,
    },
}


def sage_family(degree):
    from sage.all import EllipticCurve, PolynomialRing, QQ

    a, b, sections = family(degree)
    ring = PolynomialRing(QQ, "t")
    field = ring.fraction_field()
    curve = EllipticCurve(field, [ring(a), ring(b)])
    points = []
    for x, y, z in sections:
        x, y, z = map(ring, (x, y, z))
        points.append(curve(field(x) / z**2, field(y) / z**3))
    return curve, points


def _row(degree):
    row = next((row for row in read_families() if row["j_degree"] == degree), None)
    if row is None:
        raise ValueError(f"No family with j degree {degree}")
    return row


def family(degree):
    """Coefficients of A, B and the sections (X, Y, Z) as integer lists."""
    return read_model(_row(degree))


def certify(degree):
    """Run the independence certificate of verify.py for one family."""
    rank = verify(_row(degree))
    print(f"Degree {degree}: {rank} independent sections over Q(t)", flush=True)
    return rank

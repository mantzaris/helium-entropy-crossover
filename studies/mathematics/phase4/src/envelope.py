"""Post-seal sign witnesses. Charge omitted mass against both input conventions.
Also evaluate both signs constructively and test a much larger TV cushion.
"""

from tv_order import *


def run():
    out = []
    for a in (
        data(M, "majorization")
        .query("P!=250 and selected==1 and mask=='raw'")
        .itertuples()
    ):
        x, y = np.load(SCR / f"p{a.P}.npy", mmap_mode="r")[[a.peak - 10, a.next_t - 10]]
        v, c = rounded(x)
        w, d = rounded(y)
        c += F(str(tv(x, cut(x))))
        d += F(str(tv(y, cut(y))))
        for slack in (F(1, 10**10), F(1, 10**6)):

            def r(e, loss, sign):
                # The measured decimal percentage and its round trip differ by far less than 1e-15.
                radius = F(str(e)) + sign * (loss + slack + F(1, 10**15))
                assert radius > 0
                return (ceil if sign > 0 else floor)(radius * Q)

            u, z = r(a.tv_a, c, 1), r(a.tv_b, d, 1)
            l, h = r(a.tv_a, c, -1), r(a.tv_b, d, -1)
            low = extremal(v, w, u, z)
            high = extremal(w, v, z, u)
            first = extremal(v, w, l, h)
            second = extremal(w, v, h, l)
            for name, m, L in MBOX:

                def example(areas_):
                    lb, att = limits(areas_, m, L)
                    quadratic = areas_[0] - areas_[1]
                    return (lb if att else quadratic), quadratic

                lower = limits(low, m, L)[0]
                upper = -limits(high, m, L)[0]
                neg, qneg = example(first)
                s, qpos = example(second)
                pos = -s
                assert lower <= neg <= pos <= upper
                floor_ = F(1, 10**12)
                out.append(
                    dict(
                        P=a.P,
                        method=a.method,
                        peak=a.peak,
                        box=name,
                        slack=float(slack),
                        lower=float(lower),
                        upper=float(upper),
                        negative_test=float(neg),
                        positive_test=float(pos),
                        minimum_quadratic_example=float(qneg),
                        maximum_quadratic_example=float(-qpos),
                        protected=lower > floor_,
                        reverse_protected=upper < -floor_,
                        both=neg < -floor_ and pos > floor_,
                    )
                )
    df = save(M, "two_sided", out)
    print(
        df.groupby(["box", "slack"])[["protected", "reverse_protected", "both"]].sum()
    )


if __name__ == "__main__":
    run()

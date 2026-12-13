# The exact collision pattern in one long orbit of generators

Use the logarithmic family of slow generators at one prime with fixed stride \(r\ge5\), on \(m=\lfloor(\log_2p)/r\rfloor\) digits per lane. Under failure of Lehmer's conjecture, the following properties can be imposed on the family for any prescribed fixed arity \(t\ge2\), tolerance for the slow two-lane exponent, and positive allowance for the size of its signed full list. They hold on a positive proportion of every sufficiently large dyad. There is also an unconditional example at stride five below. [Slow family and its same-source construction](a-logarithmic-family-of-generators-at-one-order-would-witness-failure-of-lehmer.md)

There is a single generator \(z\) of order \(N>p^{1/3}\), an integer \(p^c\le L<p^{1/3}\) for some fixed \(c>0\), and a family of \(\gg\ln p\) distinct indices \(k\in[M,2M)\), \(M\asymp\ln p\). The slow generators are \(y_k=z^{q_k}\) with \(q_k=L/k\). In particular all \(q_k\) are \(\ge p^{c'}\) for some \(c'>0\). Let \(C_k=S_{rm}(y_k)\) be the ordinary binary sums of the marked generator. For all \(2\le b\le t\) and integer exponents \(0\le e_i\le(rm-1)q_k\),
\[
 \left|\sum_{i=1}^b z^{e_i}C_k\right|=|C_k|^b
 \quad\Longleftrightarrow\quad
                    e_1,\ldots,e_b\text{ are distinct modulo }q_k.       \tag{1}
\]
Thus the first \(e>0\) giving a collision for \(C_k+z^eC_k\) recovers \(q_k\) exactly. The least common multiple of these first exponents recovers \(L\), and hence every index \(k\).

There is a separate statement about the ordinary lanes at each probe's **own** mark. Call an exponent defective if the \(2m\) binary choices on the two lanes at \(w=z^e\) give fewer than \(4^m\) distinct sums in \(S_m(w^r)+w S_m(w^r)\). Throughout \(1\le e\le L\),
\[
           e\text{ defective}\quad\Longrightarrow\quad
                L/\gcd(e,L)\le r(m-1)+1.                               \tag{2}
\]
Writing \(e/L=a/b\) in lowest terms, every defect also satisfies \(a\ln R<\ln2\), where \(R=\max_\sigma|\sigma(\alpha)|>1\). Thus there are only \(O_{r,\alpha}(m)\) defective exponents in the **whole** polynomial-length interval. None occur below \(L/[r(m-1)+1]\). The band \([L/(2M),L/M]\) already contains \(\gg_{r,\alpha}m\) defects when the family is constructed with slow exponent strictly below two. Both the band and the full interval therefore have exactly order \(\ln p\) defects. The implicit constants may depend on all fixed input parameters.

## Taking a single radical for the whole family

Fix the small unit \(\alpha\), \(K=\mathbb Q(\alpha)\), \(d=[K:\mathbb Q]\), \(H=\ln M(\alpha)\), and the constants in the linked construction. On \([X,2X)\), the large integer \(u_0\) is fixed before \(X\) grows, and \(M=\lfloor\lfloor(\log_2X)/r\rfloor/(3u_0)\rfloor\). One can enlarge \(u_0\) as needed. The retained indices lie in the single class \(1\bmod W\) for a fixed \(W\) divisible by \(2r\) and by all primes \(q\) such that \(\alpha\) is a \(q\)-th power in \(K\). They are coprime to \(p-1\). For any subset of candidate indices its least common multiple \(L\) has \(T^L-\alpha\) irreducible over \(K\). The signed full list at the native \(k\)-th root has at most \(X^\eta\) different values, with \(t\eta<1\). The unconditional example below also has this strict margin at \(t=4\).

Keep all permitted indices coprime to \(p-1\). We may ensure that \(\gg_W M/\ln M\) of them are prime. The prime number theorem in the fixed class \(1\bmod W\) gives that many candidates. By Brun–Titchmarsh, the expected number of primes \(j\) in this interval dividing \(p-1\), averaged over dyadic primes \(p\), is \(\ll\sum_{M\le j<2M,\ j\text{ prime}}1/(j-1)\ll1/\ln M\). Thus the primes losing even half of these candidates have proportion tending to zero. This preserves the positive proportion with the original family. In particular the retained indices have greatest common divisor one.

Take \(L\) to be the least common multiple of all retained indices. Their retained large primes give \(\ln L\gg_W M\), while \(L\mid\operatorname{lcm}(1,\ldots,2M)\) gives \(\ln L\ll M\) by Chebyshev's estimate. The dyad has at most \(2^M\) choices of \(L\). For each choice take \(\delta^L=\alpha\), so \([K(\delta):K]=L\), and \(M(\delta)=M(\alpha)\) by the minimal polynomial \(P_{\alpha}(T^L)\). At a surviving prime \(p\) the prime-field \(L\)-th root \(z\) of the marked \(x\) is unique, has order \(N\), and reduces \(\delta\). The root \(\beta_k=\delta^{L/k}\) then reduces to \(y_k\).

## Independence of all the residue classes

Over \(K(\beta_k)\) the powers \(1,\delta,\ldots,\delta^{q_k-1}\) are a basis. Hence for distinct exponents modulo \(q_k\) and signed native values \(P_i\) on the full width-\(rm\) binary list at \(\beta_k\), any nonzero tuple gives
\[
                         \sum_i \delta^{e_i}P_i\ne0.
\]
The absolute norm of this algebraic integer is at most
\[
             (b r m)^{dL}\exp\!\left[\big(\max e_i+(rm-1)L/k\big)H\right].
\]
Indeed its polynomial in \(\delta\) has coefficient one-norm at most \(brm\) and the displayed degree bound. Its logarithm, and consequently its number of dyadic prime divisors, are at most \(\exp(O(M))(\ln X)^{O(1)}\), since \(e_i\le rm L\). There are at most \(X^{b\eta}\) tuples of values, \((1+rm L)^b\) tuples of exponents, \(M\) possible bases and \(2^M\) possible least common multiples, and at most two natural widths in the dyad. Summing over \(2\le b\le t\), the number of excluded primes is at most \(X^{t\eta+O_{r,t}(1/u_0)+o(1)}\). Choose \(u_0\) so the exponent stays below one. This simultaneously prevents every collision between distinct modular input tuples in the distinct-class case. One may work with one abstract root for each least common multiple, since conjugation preserves the set of the norms.

If two exponents agree modulo \(q_k\), write their difference as \(j q_k\) after ordering them, with \(0\le j<rm\). Since \(1,y_k^j\in C_k\), putting \(y_k^j\) at the lower exponent or \(1\) at the higher one gives distinct input tuples with the same output. This proves (1). It also proves the stated recovery since \(\operatorname{lcm}_{k}(L/k)=L/\gcd_k k=L\).

## Binary growth at the probe itself

For every \(1\le e\le L\), the field \(K(\delta^e)\) equals \(K(\delta^{\gcd(L,e)})\) by Bézout's identity and \(\delta^L=\alpha\). Its degree over \(K\) is exactly \(L/\gcd(L,e)\), by the power basis of \(\delta\). If this exceeds \(r(m-1)+1\), a nonzero signed polynomial supported on the \(2m\) exponents \(rj,rj+1\), \(0\le j<m\), cannot vanish at \(\delta^e\). On substituting \(T^e\) its coefficient one-norm is at most \(2m\) and degree at most \(e(r(m-1)+1)\). Its absolute norm at \(\delta\) is at most \((2m)^{dL}\exp[e(r(m-1)+1)H]\). There are at most \(3^{2m}\) tests, \(L\) exponents and \(2^M\) least common multiples. Thus at most
\[
                 X^{(2\log_2 3)/r+O_r(1/u_0)+o(1)}
\]
dyadic primes divide any resulting nonzero norm. This exponent is strictly below one after enlarging \(u_0\), proving (2) simultaneously with (1).

The same norm sieve, omitting exactly the zero norms, in fact preserves every signed two-lane equality at every exponent. Put \(v=\delta^e\) and \(e/L=a/b\) in lowest terms. Since \(v^b=\alpha^a\) and \([K(v):K]=b\), collect powers of any signed test polynomial by exponent modulo \(b\). Its value vanishes only if each resulting coordinate polynomial vanishes at \(\alpha^a\). Each coordinate has coefficients in \(\{-1,0,1\}\). When \(R^a\ge2\), the leading term in a nonzero coordinate strictly dominates the sum of the lower terms at a largest conjugate. Therefore the numerator \(a\) of every defective exponent is bounded in terms of \(\alpha\). With \(b\le r(m-1)+1\), this proves the \(O_{r,\alpha}(m)\) bound over the entire interval.

One can restrict the numerators further. Every divisor \(b\mid L\) is coprime to \(r\). On grouping two-lane supports by a residue modulo \(b\), the coordinate exponents lie in two classes modulo \(r\) differing by \(b^{-1}\bmod r\). Let \(h\) be the smaller of the two positive cyclic gaps between these classes. Relative to the modulus of the leading term, the sum of all possible lower moduli in a coordinate is strictly less than
\[
                  \frac{R^{-ah}+R^{-ar}}{1-R^{-ar}}.
\]
Indeed the immediately preceding class is at distance at least \(h\), the next copy of the leading class is at distance \(r\), and further terms repeat in periods of \(r\). Thus \(R^{-ah}+2R^{-ar}\le1\) excludes a defect as well. Each retained \(k\) contributes one distinct \(e=q_k\) in the marked band: taking the slow-exponent tolerance less than one forces a defect, since equality at \(4^m\) requires both individual lanes to have size \(2^m\). Finally \(L<p^{1/3}<N\) after enlarging \(u_0\), so every exponent in the full period indexes a different probe element in the original prime group.

For an unconditional instance take the Salem root \(\tau=1.176280818\ldots\) of Lehmer's polynomial at \(r=5\). On a positive proportion of primes in every sufficiently large dyad the original family has \(|A_y|=2^m\) and two-lane log growth ratio arbitrarily close to \(5\log_2\tau=1.1711626\ldots\). One may choose \(\log_2\tau<\eta<1/4\), so (1) holds up to arity four and (2) holds on the same dyads. All defects have \(a=1\), or \(a=2\) and \(b\equiv\pm1\pmod5\). Indeed \(\tau^{-3}+2\tau^{-15}<1\) and \(\tau^{-4}+2\tau^{-10}<1\), both already at the rational lower estimate \(\tau>1.176\); the latter applies to \(a=2\) and \(h=2\). The whole length-\(L\) interval has \(\Theta(\ln p)\) defective exponents, and every other exponent has exactly \(4^m\) two-lane sums. The conditional conclusion for arbitrary fixed small exponents remains equivalent to the open Lehmer gap by the packet criterion. [Unconditional stride-five inputs](a-logarithmic-family-of-generators-at-one-order-would-witness-failure-of-lehmer.md#an-unconditional-example-at-stride-five)

## Exact thresholds for the Salem example

For any fixed source and each of the finitely many admissible numerators \(a\), define \(W(a,h)\) as the least degree of a polynomial with coefficients in \(\{-1,0,1\}\), constant term one, support in the residue classes \(0,h\bmod r\), and a root at \(\alpha^a\). Use \(+\infty\) when no such polynomial exists. If \(e/L=a/b\) in lowest terms and \(h=b^{-1}\bmod r\), the exact defect condition is
\[
                \min\{bW(a,h),\,1+bW(a,-h)\}\le r(m-1)+1.               \tag{3}
\]
Indeed take a nonzero coordinate in a signed return after grouping modulo \(b\). Its least physical exponent has residue zero or one modulo \(r\). Strip that initial power and normalize the sign. The resulting polynomial at \(\alpha^a\) has support in \(0,h\) or \(0,-h\), respectively. Conversely a minimizing polynomial gives a return at the physical sites \(bi\) or \(1+bi\), respectively. The norm sieve above preserves the full signed partition.

For \(\alpha=\tau,r=5\), the following table gives the least final physical exponent needed for the existence of a collision. An exponent is defective exactly when the entry is \(\le5m-4\). Only reduced fractions \(a/b\) in \((0,1]\) with \(b\mid L\) occur.

| Numerator | \(b\equiv1\pmod5\) | \(b\equiv2\pmod5\) | \(b\equiv3\pmod5\) | \(b\equiv4\pmod5\) |
|---|---:|---:|---:|---:|
| \(a=1\) | \(26b\) | \(17b+1\) | \(17b\) | \(26b+1\) |
| \(a=2\) | \(46b\) | \(\infty\) | \(\infty\) | \(46b+1\) |
| \(a\ge3\) | \(\infty\) | \(\infty\) | \(\infty\) | \(\infty\) |

In fact \(W(1,1)=26\), \(W(1,4)>26\), \(W(1,2)=17\), \(W(1,3)>17\), \(W(2,1)=46\), and \(W(2,4)>46\). The other entries follow from the preceding dominance test. Here is a reproducible exact check. It represents field elements in the power basis modulo Lehmer's monic polynomial and meets two lists of signed sums at the necessary remainder.

```python
lower_coefficients = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1)
one = (1,) + (0,) * 9
zero = (0,) * 10

def signed_sums(columns):
    values = {zero}
    for column in columns:
        values = {
            tuple(x + sign * y for x, y in zip(value, column))
            for value in values for sign in (-1, 0, 1)
        }
    return values

def has_return(a, h, degree):
    power = one
    columns = []
    for exponent in range(a * degree + 1):
        if exponent and exponent % a == 0 and (exponent // a) % 5 in (0, h):
            columns.append(power)
        shifted = (0,) + power[:-1]
        power = tuple(x - power[-1] * c for x, c in zip(shifted, lower_coefficients))
    cut = len(columns) // 2
    left = signed_sums(columns[:cut])
    return any(
        tuple(-x - c for x, c in zip(value, one)) in left
        for value in signed_sums(columns[cut:])
    )

for a, h, degree in [(1, 1, 26), (1, 2, 17), (2, 1, 46)]:
    assert has_return(a, h, degree)
    assert not has_return(a, h, degree - 1)
    assert not has_return(a, 5 - h, degree)
```

There is a quantitative distinction at the first three powers of each marked generator. Choose \(3\mid W\), so all the retained \(k\equiv1\bmod W\) are coprime to three, and enlarge \(u_0\) so \(m/k\ge11\). At \(y=y_k\) the ordinary lane is dissociated and the exponent of the mixed sum is as close to \(5\log_2\tau\) as prescribed. The ordinary lanes at \(y^2\) and \(y^3\) are also dissociated. At \(w=y^2\),
\[
             3^m\le |S_m(w^5)+wS_m(w^5)|
                  \le 4^m(1-2^{-14})^{m/22},                           \tag{4}
\]
whereas at \(w=y^3\) the mixed sum has exactly \(4^m\) values by the table.

For the upper bound in (4), one witness at \(\tau^2\) has positive support \(0,30,31,35,36,41,45\) and negative support \(1,5,10,11,15,16,46\). Its value is zero by the same power-basis computation as above. For each residue modulo \(k\), choose its representative \(c\in[0,5k)\) with \(c\equiv0\bmod5\). The support at positions \(c+ki\) is a legal two-lane template since \(k\equiv1\bmod5\). Its value at the marked square is zero. In each of \(\lfloor m/(11k)\rfloor\) consecutive blocks of length \(55k\) lay all \(k\) such templates. All bits used are disjoint, and two of the \(2^{14}\) settings on each give identical values. Keeping just one representative of those two loses no endpoint. The number of templates is at least \(m/22\).

For the lower bound work at the native square, and write \(s_0=\tau^2\), \(B=s_0^5\). Since \(k\) is odd, the squared radical has degree \(k\) over \(\mathbb Q(\tau)\). Group the first lane by the independent coordinates of its powers \(5j\) modulo \(k\). In each coordinate the first tape is a binary word in \(B\), and the second is one with relative scalar \(v=s_0\) or \(s_0^{-4}\), by \(k\equiv1\bmod5\). Each tape starts at exponent zero and its length is \(\lfloor m/k\rfloor\) or \(\lceil m/k\rceil\). The pure first tape is injective since \(B>2\). Where both tapes are present, take the three digits \(0,1,1+v\) if \(v=s_0\), or \(0,v,1\) if \(v=s_0^{-4}\). In both cases the chosen digits have minimum gap at least \(\min(1,v)\), strictly exceeding their diameter divided by \(B-1\). These inequalities already follow from \(1.176<\tau<1.177\). If there is a sole extra top digit, both its choices are thus separated too. The leading differing position distinguishes all choices by the geometric tail bound. Every paired position contributes three choices and every single position contributes two, at least \(\sqrt3\). There are \(2m\) binary sites over the independent coordinates. Thus there are at least \(3^m\) different native sums, and the simultaneous signed norm sieve transfers this bound to the prime.

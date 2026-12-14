# A finite degree cutoff for three blocks with odd coefficient sums

Let $A,B\in\mathbb Z[T]$ have nonzero constant terms, let $c$ be an integer, and suppose $A(1),B(1),c$ are odd. Fix an integer $r$. For positive shifts satisfying $s>\deg A$ and $2s-r>s$, consider
```math
                    W_s(T)=A(T)+cT^s+T^{2s-r}B(T).
```
Suppose $B(T)\ne T^r A(T^{-1})$. The number of coefficients in either end block is unrestricted. **Every reciprocal irreducible factor at every shift divides the same explicitly computable nonzero Laurent polynomial** of exponent span at most
```math
         4E,\qquad E=\max(\deg A,\deg B-r)-\min(0,-r).               \tag{1}
```
Moreover, a nontorsion reciprocal factor can occur at only finitely many shifts, and their complete list is computable. For blocks of degrees at most $D$ and $|r|\le R$, the factor degree cutoff $4(D+R)$ holds uniformly even as the block coefficients vary. Thus below any fixed measure threshold at most the plastic number, all candidate nontorsion factors can be found within that degree bound. Nonreciprocal irreducibles satisfy Smyth's gap, and in a bounded degree the coefficients of all monic polynomials of bounded Mahler measure are bounded. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

## Computing both cutoffs

Write $A^-(T)=A(T^{-1})$ and likewise for $B$. Form the two polynomials in $U$ over $\mathbb Q(T)$
```math
        q=A+cU+T^{-r}B U^2,\qquad q'=T^r B^-+cU+A^- U^2 .
```
At $T=1$ the discriminant of $q$ is $c^2-4A(1)B(1)\equiv5\pmod8$. It cannot be a rational square. Since a rational-function square regular and nonzero at one has rational square value there, $q$ is irreducible over $\mathbb Q(T)$. If $q,q'$ share a factor, they are proportional quadratics. Comparing their linear coefficients forces equality, giving the excluded reflection $B=T^r A^-$. Hence their resultant $`J(T)=\mathop{\mathrm{Res}}_U(q,q')`$ is nonzero.

For any nonzero root $x$ of a reciprocal factor of $W_s$, both $W_s(x)$ and $W_s(x^{-1})$ vanish. It follows that $x^s$ is a common root of the two specialized quadratics, even if their leading coefficients vanish there. Consequently $J(x)=0$. The Laurent coefficients of $q$ have exponents in one interval of length $E$, and those of $q'$ lie in its negative. Each term of the Sylvester determinant uses two coefficients of each polynomial. The entire exponent span of $J$ is at most $4E$. Clearing its initial monomial therefore proves (1). This midpoint calculation allows coefficients of arbitrary magnitude. [Related elimination at other rational positions for seven signed terms](a-small-factor-of-a-seven-term-signed-word-forces-exact-reciprocity.md#a-finite-degree-bound-from-each-rational-approximation)

Factor $J$ after clearing its initial monomial and discard torsion roots. For any remaining nonzero candidate root $x$, at most two positive integers $s$ can work: the nonzero polynomial $q(x,U)$ has at most two roots and the powers $x^s$ are distinct. To compute a stopping index, put $`L=\max(|c|,\|A\|_1,\|B\|_1)`$. Evaluation gives
```math
           s\le E+\frac{\log(2L)}{h(x)},                               \tag{2}
```
where $h(x)>0$ is the absolute logarithmic Weil height. Indeed, clear the minimum exponent in all three coefficients of $q$ by multiplying by one Laurent monomial. At each archimedean embedding their maximum modulus is at most $L\max(1,|x|)^E$, and at a finite place the same holds with $L$ replaced by one. Thus their projective logarithmic height is at most $Eh(x)+\log L$. At each place the usual bound for a root of a quadratic is at most twice the largest coefficient modulus divided by the modulus of the leading coefficient, with no factor of two at a nonarchimedean place, when the root has modulus greater than one. Summing and using the product formula gives $h(x^s)\le Eh(x)+\log(2L)$. If the quadratic coefficient vanishes at $x$, use the linear equation, whose coefficient $c$ is nonzero. The values of $h(x)$ are computable from the finite factorization of $J$, and certified strictly positive lower approximations suffice for (2). Testing the remaining shifts by exact division gives the full list. The generating function that counts the nontorsion reciprocal factors at each shift is a polynomial.

## An infinite family with just one contributing shift

Take $A=1-T^2-T^3$, $B=1+T-T^2$, $c=-1$ and $r=1$. The shifts start at $s=4$. With $q$ multiplied by $T$ and $q'$ by $T^3$, the resultant is
```math
       T^2(T+1)^2(T^2-T+1)^2 f(T),\qquad
       f(T)=T^6-T^4-T^3-T^2+1 .
```
The only possible nontorsion reciprocal factor is the irreducible $f$, and exact division shows $f\mid W_5$. Take a real root $1<x<3/2$ of $f$ by its opposite endpoint signs. Then $A(x)<0$ and $B(x)>0$, so $q(x,U)$ has exactly one positive real root. That root is already $x^5$. Thus $s=5$ is the only contributing shift. Counting distinct factors by both shift and degree gives the entire generating polynomial $z^5 t^6$.

```gp
{
A=1-x^2-x^3; B=1+x-x^2; f=x^6-x^4-x^3-x^2+1;
q=x*(A-y+B*y^2/x); qstar=x^3*(x*subst(B,x,x^-1)-y+subst(A,x,x^-1)*y^2);
if(polresultant(q,qstar,y)!=x^2*(x+1)^2*(x^2-x+1)^2*f,error("resultant"));
if(!polisirreducible(f)||(A-x^5+x^9*B)%f,error("factor"));
if(subst(f,x,1)>=0||subst(f,x,3/2)<=0,error("real root interval"));
}
```

When the end blocks are signed and $c=\pm1$, each such word is a collision of ordinary binary subset sums at any prime-field root. At the natural width the characteristic-zero equality partition transfers by the usual norm estimate, so beyond the computed last shift every eligible root marked by a qualifying word in that width has binary growth rate at least $(1-\theta^{-2})/2$, where $\theta$ is the plastic number. The bound (1) grows with the packet widths and the offset. [Prime transfer and binary Gram inequality](a-19-position-test-for-the-high-degree-mahler-count.md#what-one-prime-certifies) · [All-width binary lower bound](counting-common-refinements-of-binary-sums-at-prime-roots.md#passing-from-a-joined-reading-to-a-product-polynomial)

## An effective degree cutoff for every middle position

Assume now that $A,B$ are nonconstant and squarefree. Keep $A(1),B(1),c$ odd. Place the middle monomial and upper packet at **arbitrary** positions $\deg A<s<m$, so the host is $W=A+cT^s+T^mB$. Suppose $W$ is nonreciprocal. Put $D=\max(\deg A,\deg B)$, $`L=\max(\|A\|_1,\|B\|_1,|c|)`$, and take the first integer $N\ge\max(21,5D)$ with
```math
           \frac{N}{(\log N)^3}>256 D\log(6L^2).                     \tag{3}
```
Then **every nontorsion reciprocal irreducible factor has degree less than $N$**, simultaneously at every placement of both long shifts. In particular this applies to all asymmetric seven-term signed words with fixed maximum width $D$ of the two end triples, with $L=3$. The cutoff is $O(D\log(6L^2)[\log(2D\log(6L^2))]^3)$. The simple logarithmic stopping rule is intentionally usable without constants from an intersection theorem.

Here are the changes to the rational-approximation argument giving this conclusion for arbitrary packet lengths. Over $K=\mathbb Q(T)$ use
```math
 G(V)=A^-B V^2+(AA^-+BB^--c^2)V+AB^-,
 \qquad U=-(A+BV)/c .
```
The discriminant of $G$ at $T=1$ is congruent to $5$ modulo eight, since all three constant values there are odd. Thus $G$ is irreducible over $K$. For coprime $0\le P\le Q$, $Q\ge1$, let $r=Qs-Pm$. If the resultant of $G(V)$ and $[-(A+BV)]^Q-c^Q T^r V^P$ were zero, then $U^Q=T^r V^P$ in $K(V)$. At the endpoints the latter polynomial is nonzero of degree at most one, since the packets are nonconstant. In the interior, $N(U)=A/A^-$ and $N(V)=AB^-/(A^-B)$ exactly as for a central sign. If either end ratio has a zero or pole at a finite nonzero point, it has order one in absolute value by squarefreeness. The norm identity then forces $P=1,Q=2$.

In the other case each end polynomial is reciprocal up to a scalar sign. Its value at one excludes the negative sign, and its odd coefficient sum excludes symmetric odd degree. After centering each packet, the same Chebyshev computation as for seven terms gives centered packets $E_0=-c S_P(t)/S_Q(t)$ and $C_0=-c S_{Q-P}(t)/S_Q(t)$ at a nonconstant rational function $t$. Their only possible poles are zero and infinity, forcing $Q\le3$. At $Q=3$ the equation $C_0^2=E_0^2-cE_0$ or the swapped equation gives two inversion-invariant Laurent factors with product the nonzero constant $c^2$. Both would be constant, a contradiction. Thus $P=1,Q=2$ throughout. Comparing the quadratics in $U$ gives $B=T^{2s-m}A^-$, which makes the host reciprocal. This contradiction proves the claimed resultant is nonzero at every rational approximation. Its coefficient ranges do not depend on $c$ or on the number of terms. The Sylvester bound and Dirichlet approximation give $d<4\sqrt{2mD}$ for every reciprocal factor whenever $m\ge2D$. [Quadratic norm, Chebyshev calculation and explicit resultant bound](a-small-factor-of-a-seven-term-signed-word-forces-exact-reciprocity.md#the-quadratic-field-of-the-two-equations)

If $d\le D$ there is nothing to prove. Otherwise the root $x$ and its reciprocal cannot annihilate either end packet. The quadratic $G(x^m)=0$, with its coefficients evaluated at $T=x$, has nonzero leading coefficient. All its Laurent coefficients have exponents in $[-D,D]$ and coefficient one-norm at most $3L^2$. The projective-height estimate used in (2) gives $(m-2D)h(x)\le\log(6L^2)$. For $m<4D$ the host has degree less than $5D$. For $m\ge4D$, combining the height bound and $m>d^2/(32D)$ gives
```math
           H=d h(x)<64D\log(6L^2)/d .
```
For $d\ge21$, Voutier gives $H>(\log\log d/\log d)^3/4>1/[4(\log d)^3]$. Therefore $d/(\log d)^3<256D\log(6L^2)$. The left side is increasing for real $d\ge21$. This proves (3). [Voutier's explicit height bound](https://doi.org/10.4064/aa-74-1-81-95)

For fixed $D,L$ the hosts have measure at most $3L$. The reciprocal factors on the remaining degree list are therefore finite and can be enumerated from the coefficient bound $3L\binom dj$. For signed end trinomials, **all nontorsion reciprocal factors disappear beyond a computable last upper shift $m$**. Indeed no such root can annihilate a signed trinomial: the three signed powers would sum to zero, and their inverses would sum to zero as well. Their first two elementary symmetric functions would vanish, making their cubes equal and forcing torsion. Thus the quadratic height bound applies even at the small degrees, so it suffices to check $m\le 2D+\log54/h_{\min}$, where $h_{\min}$ is any certified positive lower bound for the heights on the enumerated nontorsion list. If that list is empty there are no shifts to check. An entirely numerical alternative for the signed trinomials is to take
```math
 b_N=\min\left(\frac{\ln2}{4},\ \min_{3\le j\le N}
                  \frac1{4j}\left(\frac{\ln\ln j}{\ln j}\right)^3\right)
```
and use $m\le 2D+\ln(54)/b_N$ at all degrees. Voutier supplies the inner bounds. A nontorsion reciprocal quadratic unit has integral trace of absolute value at least three and hence height greater than $(\ln2)/4$. Rational units are torsion. This gives a last shift bound using only $D$, before factoring a single host. For general squarefree packets, reciprocal factors dividing an end packet are already in degrees at most $D$ and can persist. These conclusions cover all asymmetric words in the stated classes. The full power-sum problem also includes words with unbounded end widths and multipliers with no short relation.

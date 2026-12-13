# How many rational functions must give the same two-lane slope?

Let \(p\) be a prime, \(x,y\in\mathbb F_p^\times\), \(m\ge1\), and \(A=S_m(y)\) the binary subset sums on \(1,y,\ldots,y^{m-1}\). Put \(a=|A|\), \(b=|A+xA|\), and \(K=b/a\). For \(h=1,2\), let \(\mathcal R_h\) be the set of distinct functions in \(\mathbb Q(T)\) admitting a presentation \(P/Q\) with integer coefficients of absolute value at most \(h\), both degrees \(<m\), and \(P(y)=xQ(y)\), \(Q(y)\ne0\bmod p\). Equality of functions here means an identity over \(\mathbb Q\). The following estimates apply to each individual prime, including when many binary words in the first lane agree.

Write \(\eta=3-\log_2 6=\log_2(4/3)\). Then
\[
 |\mathcal R_1|\ \ge\ \frac{a^\eta}{K}(1-K/a).                           \tag{1}
\]
If \(K<(1/2)a^\eta\) and \(a/K\ge4\), there is also the stronger bound
\[
                         |\mathcal R_2|\ge a/K-1 .                         \tag{2}
\]
In particular a failure \(K\le a^\kappa\) with fixed \(\kappa<\eta\) forces at least \(a^{1-\kappa}-1\) genuinely different rational functions of coefficient height at most two to give the same \(x\) at \(y\), for large \(a\). For a two-lane prime test take \(y=x^r\) and \(m=\lfloor (\log_2p)/r\rfloor\). At order \(>p^{1/3}\) and fixed \(r\), the \(m\) individual powers are distinct for all sufficiently large \(p\), so \(a\to\infty\).

## A sharp energy bound on representative binary words

Choose one binary polynomial for each of the \(a\) elements of \(A\) and let \(W\) be this set of polynomials. Evaluation on \(W\) is injective. The additive energy \(E(W)\) counts \(U+V=U'+V'\) as **polynomial identities** with entries in \(W\). The coefficient vectors form a subset of the Boolean cube with sums in the integer lattice. Hence \(E(W)\le a^{\log_2 6}\). For every nonzero \(f\in\mathbb Q(T)\), Cauchy–Schwarz on the difference multiplicities gives \(E(W,fW)\le\sqrt{E(W)E(fW)}=E(W)\). [Kane and Tao, Theorem 7](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v24i2p31)

Map \(W^2\) to \(A+xA\) by \((U,V)\mapsto U(y)+xV(y)\). Cauchy–Schwarz on the \(b\) fibers gives at least \(a^4/b\) ordered collisions, including exactly \(a^2\) identical pairs. Every other collision gives the function \(f=-(U-U')/(V-V')\) in \(\mathcal R_1\). Both evaluated differences are nonzero by the choice of \(W\) and \(x\ne0\). At most \(a^{\log_2 6}\) collisions can give the same function by the mixed energy bound. Division proves (1). More precisely, for any specified collection of \(L\) rational functions, the fraction of the nonidentical collisions it can explain is at most \(LK/[a^\eta(1-K/a)]\) whenever \(K<a\).

## Directions from one residue fiber

Take a largest fiber \(F\subset W^2\), of size \(s\ge a/K\). Regard its members as points of the formal plane \(\mathbb Q(T)^2\), with coordinates \(V,U\) in that order. Distinct points of \(F\) have distinct first coordinates after evaluation at \(y\). Specializing the indeterminate at a real transcendental number embeds this plane into \(\mathbb R^2\) preserving collinearities and equality of directions.

If \(F\) is noncollinear it determines at least \(s-1\) distinct directions. Each has finite slope, and its negative belongs to \(\mathcal R_1\). [Ungar's direction theorem](https://doi.org/10.1016/0097-3165(82)90045-0)

Otherwise translate one point of \(F\) to the origin. Its \(s\) differences now lie on a single formal line. By (1) and the two hypotheses of (2), the nonidentical modular collisions cannot all have this formal direction: \(a^\eta(1-K/a)/K>1\), and the same counting proof uses only directions actually realized by collisions. Take an off-line difference \(w\) from such a collision. Both \(w\) and all the translated points evaluate onto the same line \(U(y)+xV(y)=0\). At most one translated point has first coordinate evaluating to that of \(w\). From \(w\), the other translated points define distinct slopes, since their formal line does not contain \(w\). The coordinate differences on these segments have height at most two, being differences between two differences of binary words. Their negative slopes therefore belong to \(\mathcal R_2\). This gives at least \(s-1\) functions and proves (2).

There is a finite short-relation consequence. Fix any \(P_0/Q_0\in\mathcal R_1\) realized by a nonidentical collision. Every different \(P/Q\in\mathcal R_2\) yields the nonzero polynomial \(P Q_0-P_0 Q\), of degree at most \(2m-2\), vanishing at \(y\), with coefficient height at most \(4m\). For \(p>8m\), distinct height-two functions here remain distinct over \(\mathbb F_p(T)\), since their cross products have coefficient height at most \(8m\) and their denominators are nonzero at \(y\). Different functions can give the same polynomial in this construction. A bound on the number of rational functions that can coincide at the high-order \(y=x^r\) would constrain the original mixed growth by (2). Establishing a strong enough bound uniformly at a fixed stride remains open.

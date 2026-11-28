# Conditions for lifting prescribed two-isogeny classes

Working paper source, round three

For coprime $r,s$, put $A=r^2+s^2$ and $B=r^4-r^2s^2+s^4$. A pair representation of $D$ yields $D=c^6AB$ with coprime $A,B$. The prescribed Kummer class is the squarefree part $\beta$ of $B$. The two-isogeny Selmer matrix of the previous round depends only on the squarefree part $d$ of $D$.

## Extra lifting rows

Suppose a prime $q\equiv5\bmod12$ has $v_q(D)\not\equiv0\bmod6$. It must divide $A$, and $B\equiv-3r^2s^2\bmod q$ gives $(\beta/q)=-1$. This adds an affine row, even when $v_q(D)$ is even. For $q\equiv1\bmod12$ and $v_q(D)\equiv2,4\bmod6$, the two possibilities $q\mid A$ and $q\mid B$ give $\ell_q(\beta)=0$ and $\ell_q(\beta)=\ell_q(d)+\eta_q$, respectively. They coincide when $\ell_q(d)=\eta_q$, giving an extra homogeneous row. The fibers $D=633025$ and $D=6359977$ are everywhere locally soluble and each has a nonzero supported Selmer class. Each class fails one of the new rows. Chebotarev gives infinitely many such parameters of the form $D=q^2p$ for fixed suitable $q$. See [the full proof and certificates](../descent/primitive_factor_rows.md).

## Joint conditions

For every pair, $\beta_{ij}\equiv5\bmod8$ if and only if the two 2-adic valuations differ by one. Within a common 7-adic valuation level, the Legendre symbol of $\beta_{ij}$ at 7 detects whether the normalized unit residues agree up to sign. The edges with symbol $-1$ form a complete multipartite graph with at most three parts. Quadratic reciprocity also gives

$$
\sum_{q\mid\beta_{ij}}\eta_q
\equiv [v_2(x_i)=v_2(x_j)]+[v_3(x_i)=v_3(x_j)]\pmod2 .
$$

These formulas couple the ten pair classes even when their supports are disjoint. The original difference $f^6-x_{(p)}^6$ records the size of the lowest valuation level of the remaining variables and constrains the corresponding symbols. See [the joint sign analysis](../descent/local_sign_patterns.md).

The five-summand equation remains unresolved. Actual left-hand coordinates with disjoint support can still pass all of these pair conditions and any prescribed finite set of right-hand congruences.

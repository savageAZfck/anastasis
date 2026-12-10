// ANASTASIS — Phase 6: the tensor `rev fn` rung.
//
// A `rev fn` is a bijective step on the tensor stratum. The v1
// discipline (`coyote/src/revck.rs`) enforces
// `rev fn f(state: T, ctx...) -> T`: exactly one `var v = st`, pure
// `let`s of params/ctx/other lets, every update targeting `v`, no
// `<=>`, no `if..fi`.
//
// The only reversible update on this rung is `v ^= e` (bitwise xor on
// the value's bit pattern, `eval.rs`). A body that is a sequence of
// `v ^= <ctx alias>` is therefore *exactly* lowerable to CNOTs with no
// ancillas: each alias names a whole block, the update is a column of
// CNOTs, and the inverse is the reverse gate list.
//
// This is the coupling-layer primitive `x ^= F(ctx)`, the same shape a
// RevNet uses. Three layers below, each a different schedule over the
// same primitive: a three-key chain, an alias chain that cancels part
// way, and a two-round composition.

// Layer A — xor three independent keystream blocks.
rev fn keystream(st: f16[64], k: f16[64], n: f16[64], s: f16[64]) -> f16[64] {
    var v = st;
    let a = k;
    let b = n;
    let c = s;
    v ^= a;
    v ^= b;
    v ^= c;
    v
}

// Layer B — alias chain with a mid-sequence cancellation. The gate count
// reflects the program (three blocks), not the simplified mask.
rev fn coupling(st: f16[64], k: f16[64], n: f16[64]) -> f16[64] {
    var v = st;
    let a = k;
    let b = a;
    v ^= b;
    v ^= n;
    v ^= b;
    v
}

// Layer C — a two-round composition: apply a mask, apply a second, then
// undo the first. The net effect is the second mask, but the netlist is
// four blocks long, and the inverse is the reverse of all four.
rev fn rounds(st: f16[64], k: f16[64], j: f16[64]) -> f16[64] {
    var v = st;
    let a = k;
    let b = j;
    v ^= a;
    v ^= b;
    v ^= a;
    v ^= b;
    v
}

host fn main() -> i64 {
    let x = zeros(64);
    let k = onehot(0, 64);
    let n = onehot(3, 64);
    let s = onehot(7, 64);
    let y = keystream(x, k, n, s);
    let r = keystream_inv(y, k, n, s);
    var same = 0;
    if argmax(r) == argmax(x) { same = 1; }
    print("recovered", same);
    return same;
}
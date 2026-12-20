// Each entry point uses the same three storage bindings.
@group(0) @binding(0) var<storage, read> data: array<f32>;
@group(0) @binding(1) var<storage, read> params: array<f32>;
@group(0) @binding(2) var<storage, read_write> out: array<f32>;

fn xyz(k: u32) -> vec3<f32> {
    return vec3<f32>(data[k], data[k+1], data[k+2]);
}

@compute @workgroup_size(128)
fn fourier(@builtin(global_invocation_id) id: vec3<u32>) {
    if id.x >= arrayLength(&out) { return; }
    let p = xyz(3*id.x);
    var value = 0.0;
    for (var k = 0u; k < arrayLength(&params); k += 5u) {
        let v = vec3<f32>(params[k], params[k+1], params[k+2]);
        value += params[k+4] * sin(dot(p,v) + params[k+3]);
    }
    out[id.x] = value;
}

// Each row contains an offset and a count into the edge vector buffer.
@compute @workgroup_size(128)
fn laplacian(@builtin(global_invocation_id) id: vec3<u32>) {
    let i = id.x;
    if 3*i >= arrayLength(&out) { return; }
    let start = u32(params[2*i]);
    let n = u32(params[2*i+1]);
    var delta = vec3<f32>(0.0);
    for (var j = 0u; j < n; j++) { delta += xyz(3*(start+j)); }
    delta *= 0.5 / f32(max(1u,n));
    out[3*i] = delta.x;
    out[3*i+1] = delta.y;
    out[3*i+2] = delta.z;
}

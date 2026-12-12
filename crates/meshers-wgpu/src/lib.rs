//! Experimental device computations. No adapter is opened until explicitly requested.
//! Approximate field signs and in-sphere scores are for screening only.
#![forbid(unsafe_code)]
use meshers_core::{
    Mesh, Point,
    accelerator::{Factory, Group, Optimizer},
    fourier::Fourier,
    implicit::ScalarField,
    sub,
};
pub use wgpu::{Backends, PowerPreference};
use wgpu::{BufferUsages as Usage, util::DeviceExt};

#[derive(Clone)]
pub struct Compute {
    device: wgpu::Device,
    queue: wgpu::Queue,
    fourier: wgpu::ComputePipeline,
    inspect: wgpu::ComputePipeline,
    smooth: wgpu::ComputePipeline,
    pub name: String,
}

impl Compute {
    /// Request hardware explicitly. Pass Backends::METAL, VULKAN or DX12 to pin the API.
    pub fn new(backends: Backends) -> Result<Self, String> {
        Self::with_preference(backends, PowerPreference::HighPerformance)
    }

    /// A low-power preference can select the integrated device on hybrid laptops.
    pub fn with_preference(
        backends: Backends,
        power_preference: PowerPreference,
    ) -> Result<Self, String> {
        let instance = wgpu::Instance::new(&wgpu::InstanceDescriptor {
            backends,
            ..Default::default()
        });
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference,
            ..Default::default()
        }))
        .map_err(|e| e.to_string())?;
        let info = adapter.get_info();
        if info.device_type == wgpu::DeviceType::Cpu {
            return Err("software adapter".into());
        }
        let (device, queue) =
            pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor::default()))
                .map_err(|e| e.to_string())?;
        device.push_error_scope(wgpu::ErrorFilter::Validation);
        let module = device.create_shader_module(wgpu::include_wgsl!("mesh.wgsl"));
        let pipeline = |entry| {
            device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some(entry),
                layout: None,
                module: &module,
                entry_point: Some(entry),
                compilation_options: Default::default(),
                cache: None,
            })
        };
        let (fourier, inspect, smooth) = (
            pipeline("fourier"),
            pipeline("inspect"),
            pipeline("laplacian"),
        );
        if let Some(e) = pollster::block_on(device.pop_error_scope()) {
            return Err(e.to_string());
        }
        Ok(Self {
            device,
            queue,
            fourier,
            inspect,
            smooth,
            name: format!("{:?} {}", info.backend, info.name),
        })
    }

    fn run(
        &self,
        pipe: &wgpu::ComputePipeline,
        data: &[f32],
        params: &[f32],
        n: usize,
        width: usize,
    ) -> Result<Vec<f32>, String> {
        if n == 0 {
            return Ok(vec![]);
        }
        let limits = self.device.limits();
        if n.div_ceil(128) > limits.max_compute_workgroups_per_dimension as usize
            || data.len().max(params.len()).max(n * width)
                > limits.max_storage_buffer_binding_size as usize / 4
            || data.is_empty()
            || params.is_empty()
            || data.iter().chain(params).any(|x| !x.is_finite())
        {
            return Err("invalid or oversized GPU batch".into());
        }
        let input = |src: &[f32]| {
            self.device
                .create_buffer_init(&wgpu::util::BufferInitDescriptor {
                    label: None,
                    usage: Usage::STORAGE,
                    contents: bytemuck::cast_slice(src),
                })
        };
        let size = (n * width * 4) as u64;
        let buffer = |usage| {
            self.device.create_buffer(&wgpu::BufferDescriptor {
                label: None,
                usage,
                size,
                mapped_at_creation: false,
            })
        };
        let buffers = [
            input(data),
            input(params),
            buffer(Usage::STORAGE | Usage::COPY_SRC),
        ];
        let staging = buffer(Usage::MAP_READ | Usage::COPY_DST);
        let entries = std::array::from_fn::<_, 3, _>(|i| wgpu::BindGroupEntry {
            binding: i as u32,
            resource: buffers[i].as_entire_binding(),
        });
        let group = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: None,
            layout: &pipe.get_bind_group_layout(0),
            entries: &entries,
        });
        let mut encoder = self.device.create_command_encoder(&Default::default());
        {
            let mut pass = encoder.begin_compute_pass(&Default::default());
            pass.set_pipeline(pipe);
            pass.set_bind_group(0, &group, &[]);
            pass.dispatch_workgroups(n.div_ceil(128) as u32, 1, 1);
        }
        encoder.copy_buffer_to_buffer(&buffers[2], 0, &staging, 0, size);
        let index = self.queue.submit([encoder.finish()]);
        let (send, recv) = std::sync::mpsc::channel();
        staging.slice(..).map_async(wgpu::MapMode::Read, move |r| {
            let _ = send.send(r);
        });
        self.device
            .poll(wgpu::PollType::Wait {
                submission_index: Some(index),
                timeout: Some(std::time::Duration::from_secs(30)),
            })
            .map_err(|e| e.to_string())?;
        recv.recv()
            .map_err(|e| e.to_string())?
            .map_err(|e| e.to_string())?;
        let out: Vec<f32> = bytemuck::cast_slice(&staging.slice(..).get_mapped_range()).to_vec();
        staging.unmap();
        Ok(out)
    }

    /// Approximate band membership with an explicit empirical guard in field units.
    /// Returned count includes every CPU recheck. Use f64 for final geometry.
    pub fn classify(
        &self,
        f: &Fourier,
        points: &[Point],
        [lo, hi]: [f64; 2],
        guard: f64,
    ) -> Result<(Vec<bool>, usize), String> {
        if !lo.is_finite() || !hi.is_finite() || lo >= hi || !guard.is_finite() || guard <= 0. {
            return Err("invalid band or guard".into());
        }
        let xyz: Vec<_> = points.iter().flatten().map(|&x| x as f32).collect();
        let coeff: Vec<_> = f.modes().iter().flatten().map(|&x| x as f32).collect();
        let raw = self.run(&self.fourier, &xyz, &coeff, points.len(), 1)?;
        let mut checks = 0;
        let mut signs = Vec::with_capacity(points.len());
        for (&p, v) in points.iter().zip(raw) {
            let mut v = f64::from(v);
            if !v.is_finite() || (v - lo).abs().min((v - hi).abs()) <= guard {
                v = f.value(p);
                checks += 1;
            }
            if !v.is_finite() {
                return Err("nonfinite reference field".into());
            }
            signs.push(lo < v && v < hi);
        }
        Ok((signs, checks))
    }

    /// Approximate mean ratio and in-sphere score for each positively oriented
    /// tet. Positive scores suggest conflicts. Never use to commit a cavity.
    pub fn inspect(&self, cells: &[[Point; 4]], query: Point) -> Result<Vec<[f32; 2]>, String> {
        let xyz: Vec<_> = cells
            .iter()
            .flatten()
            .flatten()
            .map(|&x| x as f32)
            .collect();
        let raw = self.run(
            &self.inspect,
            &xyz,
            &query.map(|x| x as f32),
            cells.len(),
            2,
        )?;
        if !raw.iter().all(|v| v.is_finite()) {
            return Err("degenerate or out-of-range tetrahedron".into());
        }
        Ok(raw.as_chunks::<2>().0.to_vec())
    }

    fn displacements(
        &self,
        mesh: &Mesh,
        neighbors: &[Vec<usize>],
        color: &[usize],
    ) -> Result<Vec<Point>, String> {
        let mut edges = Vec::new();
        let mut rows = Vec::new();
        for &g in color {
            let row = &neighbors[g];
            rows.extend([(edges.len() / 3) as f32, row.len().saturating_sub(1) as f32]);
            if let Some((&v, rest)) = row.split_first() {
                for &j in rest {
                    edges.extend(sub(mesh.points[j], mesh.points[v]).map(|x| x as f32));
                }
            }
        }
        if edges.is_empty() {
            return Ok(vec![[0.; 3]; color.len()]);
        }
        let raw = self.run(&self.smooth, &edges, &rows, color.len(), 3)?;
        Ok(raw
            .as_chunks::<3>()
            .0
            .iter()
            .map(|a| [a[0].into(), a[1].into(), a[2].into()])
            .collect())
    }
}

struct Smoother {
    gpu: Compute,
    neighbors: Vec<Vec<usize>>,
}

/// Under-relaxed Laplacian proposals on interior singleton groups only.
/// Meshers projects and accepts them on the CPU in double precision.
impl Factory for Compute {
    fn create(
        &self,
        mesh: &Mesh,
        groups: &[Group],
        _: &[Vec<usize>],
        _: &[usize],
    ) -> Result<Box<dyn Optimizer>, String> {
        let mut boundary = vec![false; mesh.points.len()];
        for &v in mesh.surface.iter().flatten() {
            boundary[v] = true
        }
        let neighbors = groups
            .iter()
            .map(|(members, cells, _)| {
                let &[v] = members.as_slice() else {
                    return vec![];
                };
                if boundary[v] {
                    return vec![];
                }
                let mut adjacent: Vec<_> = cells
                    .iter()
                    .flat_map(|&t| mesh.tets[t])
                    .filter(|&j| j != v)
                    .collect();
                adjacent.sort_unstable();
                adjacent.dedup();
                adjacent.insert(0, v);
                adjacent
            })
            .collect();
        Ok(Box::new(Smoother {
            gpu: self.clone(),
            neighbors,
        }))
    }
}

impl Optimizer for Smoother {
    fn proposals(
        &mut self,
        mesh: &Mesh,
        color: &[usize],
        _: f64,
        _: f64,
        _: f64,
        _: usize,
    ) -> Result<Vec<Point>, String> {
        self.gpu.displacements(mesh, &self.neighbors, color)
    }
    fn synchronize_updates(&mut self, _: &Mesh, _: &[usize]) -> Result<(), String> {
        Ok(())
    }
}

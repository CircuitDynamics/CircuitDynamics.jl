module CircuitDynamicsGPUCUDAExt

using CircuitDynamicsGPU
using CUDA

struct CUDABackend <: CircuitDynamicsGPU.AbstractBackend end
CircuitDynamicsGPU.backend_name(::CUDABackend) = :cuda
CircuitDynamicsGPU.execution_backend(::CUDABackend) = CUDA.CUDABackend()
CircuitDynamicsGPU.backend_array(::CUDABackend, x) = CUDA.CuArray(x)

function CircuitDynamicsGPU.select_backend(::Val{:cuda})
    CUDA.functional() ||
        throw(CircuitDynamicsGPU.GPUCompileError(:backend, "CUDA is loaded but no functional CUDA device is available"))
    return CUDABackend()
end

end

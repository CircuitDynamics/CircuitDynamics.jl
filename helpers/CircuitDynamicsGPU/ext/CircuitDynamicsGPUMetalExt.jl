module CircuitDynamicsGPUMetalExt

using CircuitDynamicsGPU
using Metal

struct MetalBackend <: CircuitDynamicsGPU.AbstractBackend end
CircuitDynamicsGPU.backend_name(::MetalBackend) = :metal
CircuitDynamicsGPU.execution_backend(::MetalBackend) = Metal.MetalBackend()
CircuitDynamicsGPU.backend_array(::MetalBackend, x) = Metal.MtlArray(x)

function CircuitDynamicsGPU.select_backend(::Val{:metal})
    Metal.functional() ||
        throw(CircuitDynamicsGPU.GPUCompileError(:backend, "Metal is loaded but no functional Apple GPU is available"))
    return MetalBackend()
end

end

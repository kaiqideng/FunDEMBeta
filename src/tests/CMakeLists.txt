function(fundem_enable_warnings target)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(
            "${target}"
            PRIVATE
                "$<$<COMPILE_LANGUAGE:CXX>:-Wall;-Wextra;-Wpedantic>"
                "$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-Wall,-Wextra>"
        )
    elseif(MSVC)
        target_compile_options(
            "${target}"
            PRIVATE
                "$<$<COMPILE_LANGUAGE:CXX>:/W4>"
        )
    endif()
endfunction()

function(fundem_add_cpp_test target test_name source)
    add_executable("${target}" "${source}")
    target_link_libraries("${target}" PRIVATE FunDEM::FunDEM)
    fundem_enable_warnings("${target}")
    set_target_properties(
        "${target}"
        PROPERTIES
            CXX_STANDARD 17
            CXX_STANDARD_REQUIRED YES
            CXX_EXTENSIONS NO
    )
    add_test(NAME "${test_name}" COMMAND "${target}")
    set_tests_properties("${test_name}" PROPERTIES LABELS "unit;cpu")
endfunction()

fundem_add_cpp_test(
    fundem_physics_test
    FunDEM.Physics
    PhysicsTest.cpp
)

fundem_add_cpp_test(fundem_random_shape_test FunDEM.RandomShape RandomShapeTest.cpp)
fundem_add_cpp_test(fundem_material_pair_test FunDEM.MaterialPair MaterialPairTest.cpp)
fundem_add_cpp_test(fundem_contact_pair_response_test FunDEM.ContactPairResponse ContactPairResponseTest.cpp)
fundem_add_cpp_test(fundem_point_grid_test FunDEM.PointGrid PointGridTest.cpp)
if(FUNDEM_HAS_OPENMP)
    target_link_libraries(fundem_point_grid_test PRIVATE OpenMP::OpenMP_CXX)
endif()
set_tests_properties(FunDEM.PointGrid PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2" TIMEOUT 60)

find_package(Threads REQUIRED)
fundem_add_cpp_test(fundem_host_container_binding_test FunDEM.HostContainerBinding HostContainerBindingTest.cpp)
target_link_libraries(fundem_host_container_binding_test PRIVATE Threads::Threads)

fundem_add_cpp_test(fundem_ls_geometry_test FunDEM.LSGeometry LSGeometryTest.cpp)
set_tests_properties(FunDEM.LSGeometry PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2" TIMEOUT 120)

fundem_add_cpp_test(fundem_ls_primitive_test FunDEM.LSPrimitive LSPrimitiveTest.cpp)
set_tests_properties(FunDEM.LSPrimitive PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2" TIMEOUT 120)

fundem_add_cpp_test(fundem_ls_contact_parallel_test FunDEM.LSContactParallel LSContactParallelTest.cpp)
if(FUNDEM_HAS_OPENMP)
    target_link_libraries(fundem_ls_contact_parallel_test PRIVATE OpenMP::OpenMP_CXX)
endif()

fundem_add_cpp_test(
    fundem_sph_cpu_state_test
    FunDEM.SPHState.CPU
    SPHCPUStateTest.cpp
)

fundem_add_cpp_test(fundem_sph_robustness_test FunDEM.SPHRobustness SPHRobustnessTest.cpp)

fundem_add_cpp_test(
    fundem_sph_coupling_test
    FunDEM.SPHCoupling
    SPHCouplingTest.cpp
)

fundem_add_cpp_test(
    fundem_fiber_test
    FunDEM.Fiber
    FiberTest.cpp
)
set_tests_properties(FunDEM.Fiber PROPERTIES LABELS "integration;cpu" TIMEOUT 300)

if(TARGET ondemShearFlowCheck)
    add_test(NAME FunDEM.ONDEM.PeriodicShear COMMAND ondemShearFlowCheck)
    add_test(NAME FunDEM.ONDEM.ShearIO COMMAND ondemShearFlowIOCheck)
    add_test(NAME FunDEM.ONDEM.ExternalContactForce COMMAND ondemShearFlowExternalForceCheck)
    set_tests_properties(FunDEM.ONDEM.PeriodicShear FunDEM.ONDEM.ShearIO FunDEM.ONDEM.ExternalContactForce
        PROPERTIES LABELS "validation;cpu" TIMEOUT 30 ENVIRONMENT "OMP_NUM_THREADS=2")
endif()

if(FUNDEM_HAS_CUDA)
    function(fundem_add_cuda_test target test_name source)
        add_executable("${target}" "${source}")
        target_link_libraries("${target}" PRIVATE FunDEM::FunDEM)
        fundem_enable_warnings("${target}")

        set_target_properties(
            "${target}"
            PROPERTIES
                CXX_STANDARD 17
                CXX_STANDARD_REQUIRED YES
                CXX_EXTENSIONS NO
                CUDA_STANDARD 17
                CUDA_STANDARD_REQUIRED YES
                CUDA_EXTENSIONS NO
        )

        if(FUNDEM_CUDA_ARCHITECTURES)
            set_target_properties(
                "${target}"
                PROPERTIES
                    CUDA_ARCHITECTURES "${FUNDEM_CUDA_ARCHITECTURES}"
            )
        endif()

        if(FUNDEM_ENABLE_CUDA_DEVICE_DEBUG)
            target_compile_options(
                "${target}"
                PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-G;-g;-O0>"
            )
        elseif(FUNDEM_ENABLE_CUDA_LINEINFO)
            target_compile_options(
                "${target}"
                PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-lineinfo>"
            )
        endif()

        add_test(NAME "${test_name}" COMMAND "${target}")
        set_tests_properties("${test_name}" PROPERTIES LABELS "unit;cuda")
    endfunction()

    fundem_add_cuda_test(
        fundem_math_test
        FunDEM.Math
        MathTest.cu
    )

    fundem_add_cuda_test(
        fundem_contact_material_test
        FunDEM.ContactMaterial.GPU
        ContactMaterialTest.cu
    )

    fundem_add_cuda_test(
        fundem_ls_contact_search_test
        FunDEM.LSContactSearch.GPU
        LSContactSearchTest.cu
    )

    fundem_add_cuda_test(
        fundem_thrust_temporary_storage_test
        FunDEM.ThrustTemporaryStorage.GPU
        ThrustTemporaryStorageTest.cu
    )

    fundem_add_cuda_test(
        fundem_host_device_test
        FunDEM.HostAoSDeviceSoA
        HostAoSDeviceSoATest.cu
    )

    fundem_add_cuda_test(
        fundem_sph_state_test
        FunDEM.SPHState
        SPHStateTest.cu
    )
    fundem_add_cuda_test(
        fundem_sph_robustness_gpu_test
        FunDEM.SPHRobustness.GPU
        SPHRobustnessTest.cu
    )
else()
    message(STATUS "CUDA tests are skipped because CUDA is unavailable.")
endif()

fundem_add_cpp_test(fundem_bond_fracture_test FunDEM.BondFracture BondFractureTest.cpp)
fundem_add_cpp_test(fundem_bond_definition_test FunDEM.BondDefinition BondDefinitionTest.cpp)
fundem_add_cpp_test(fundem_runtime_particle_mutation_test FunDEM.RuntimeParticleMutation RuntimeParticleMutationTest.cpp)
fundem_add_cpp_test(fundem_device_handoff_test FunDEM.DeviceHandoff DeviceHandoffTest.cpp)
set_tests_properties(FunDEM.DeviceHandoff PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2" TIMEOUT 120)

add_subdirectory(BondFracture)

fundem_add_cpp_test(fundem_surface_node_mapping_test FunDEM.SurfaceNodeMapping SurfaceNodeMappingTest.cpp)
set_tests_properties(FunDEM.SurfaceNodeMapping PROPERTIES TIMEOUT 60)

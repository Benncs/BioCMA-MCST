test_container = executable(
    'test_container',
    'test_container.cpp',
    dependencies: [mc_dependency, biomodel_dependency],
)
test('test_container', test_container)

if ceral_found and not use_cuda
    test_serde_kview = executable(
        'test_serde_kview',
        'test_serde_kview.cpp',
        dependencies: [mc_dependency, cereal_dependency],
    )
    test_serde_container = executable(
        'test_serde_container',
        'test_serde_container.cpp',
        dependencies: [mc_dependency, cereal_dependency],
    )
    test('test_serde_kview', test_serde_kview)
    test('test_serde_container', test_serde_container)

    test_events_tally = executable(
        'test_events_tally',
        'test_events_tally.cpp',
        dependencies: [mc_dependency, cereal_dependency],
    )
    test('test_events_tally', test_events_tally)
endif

arg = []
if ci_execution
    arg = ['-DCI_TEST']
endif
test_rng_2 = executable(
    'test_rng_2',
    'test_rng_2.cpp',
    dependencies: [mc_dependency],
    cpp_args: arg,
)
test('test_rng_2', test_rng_2, timeout: -1)



test_model_sppecies_name = executable(
    'test_model_sppecies_name',
    'test_model_sppecies_name.cpp',
    dependencies: [mc_dependency],
    include_directories: private_mc,
    cpp_args: arg,
)
test('test_model_sppecies_name', test_model_sppecies_name, timeout: -1)

# if not ci_execution
# t2 = executable('test_rng_long', 'test_rng_long.cpp',dependencies:[mc_dependency])
# test('test_rng_long',t2,timeout: -1)
# endif


test_team_strategy = executable(
    'test_team_strategy',
    'test_team_strategy.cpp',
    dependencies: [mc_dependency],
    cpp_args: arg,
)
test('test_team_strategy', test_team_strategy, timeout: -1)

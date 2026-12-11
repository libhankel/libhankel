
# UNITY

unity_inc = include_directories('../submodules/unity/src')

unity_lib = static_library(
  'unity',
  '../submodules/unity/src/unity.c',
  include_directories : unity_inc,
  c_args : ['-DUNITY_INCLUDE_DOUBLE']
)

unity_dep = declare_dependency(
  link_with : unity_lib,
  include_directories : unity_inc
)


subdir('utils_for_tests')

tests = [
  'test_analytical.c',
  'test_hankel_DHT.c',
  'test_hankel_QWE_Chave.c',
  'test_hankel_QWE_Key.c',
  'test_integrate_ctm.c',
  'test_hankel_transform.c',
  'test_strategies_vs_analytical.c',
  'test_form_factors.c',
  'test_hankel_DE_Ogata.c',
  'test_hankel_DE_Ooura.c',
  'test_bessel_wrapper.c',
  'test_interp_cubic.c',
  'test_interp_linear.c',
  'test_interp_loglinear.c',
  'test_tabulated_ff.c',
  'test_hankel_G0.c',
  'test_hankel_FFTLog.c',
]
test_inc = include_directories('.')   

foreach t : tests
  exe = executable(
    t.replace('.c', '').replace('tests/', ''),
    t,
    dependencies : [
      hankel_dep, 
      unity_dep, 
      test_utils_dep
    ],
    include_directories: test_inc,
  )
  test(t, exe)
endforeach


# run with meson test -C build
#test('mylib works', test_exe, args: [meson.current_source_dir() / 'tests/data.csv'])

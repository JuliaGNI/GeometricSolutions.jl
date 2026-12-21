using ExplicitImports
using GeometricSolutions
using HDF5
using Test

const NON_PUBLIC_IMPORTS = (
    :H5DataStore, # HDF5 (in GeometricSolutionsHDF5Ext, scanned when loaded)
)

const NON_PUBLIC_QUALIFIED = (
    :Callable, # Base
)

test_explicit_imports(
    GeometricSolutions;
    # The package loads its dependencies with `using`, not with an explicit import list.
    no_implicit_imports = false,
    all_explicit_imports_are_public = (; ignore = NON_PUBLIC_IMPORTS),
    all_qualified_accesses_are_public = (; ignore = NON_PUBLIC_QUALIFIED)
)

ext = Base.get_extension(GeometricSolutions, :GeometricSolutionsHDF5Ext)
@test ext isa Module
test_explicit_imports(
    ext;
    all_explicit_imports_are_public = (; ignore = NON_PUBLIC_IMPORTS)
)

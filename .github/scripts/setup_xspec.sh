#!/usr/bin/env bash -e

if [[ "x${CONDA_PREFIX}" == "x" ]];
then
    echo "Error: CONDA_PREFIX not set. This should be set for active Conda environments."
    exit 1
fi

if [[ -z ${HEADAS} ]];
then
    echo "Error: HEADAS not set. Check that Xspec is installed in the Conda environment."
    exit 1
fi
echo "HEADAS=${HEADAS}"

#Set the xspec_root as the top of the Conda environment
xspec_root=${CONDA_PREFIX}
xspec_library_path=${xspec_root}/lib/
xspec_include_path=${xspec_root}/include/

case "${XSPECVER}" in
  12.1*.* )
      xspec_version_string="${XSPECVER:0:7}"
      ;;
  *)
      echo "Xspec version listed currently unsupported in GitHub Actions jobs."
      exit 1
      ;;
esac

echo "* configuring XSPEC"

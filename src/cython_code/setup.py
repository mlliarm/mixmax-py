###########################################################################################
#
# mixmax-py - construction and spectral analysis of the MIXMAX C-system matrices A(N,s,m).
#
# Copyright (C) 2019-2026  Michail Liarmakopoulos <mlliarm@yandex.com>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
###########################################################################################

# distutils was removed in Python 3.12: use setuptools.
from setuptools import setup, Extension
from Cython.Build import cythonize

# Name the extension explicitly: otherwise the __init__.py files make Cython call it
# src.cython_code.create_matrix_fast3, and build_ext --inplace puts it in a wrong folder.
setup(
    ext_modules=cythonize(
        [Extension("create_matrix_fast3", ["create_matrix_fast3.pyx"])],
        compiler_directives={"language_level": "3"},
    )
)

#!/usr/bin/env python3
"""Biotite MCP Server - Structural bioinformatics interface using the biotite library."""

import os
from typing import Optional

from fastmcp import FastMCP
from biotite_mcp.structure_server import StructureServer
from biotite_mcp.sequence_server import SequenceServer
from biotite_mcp.database_server import DatabaseServer

# Configuration
DEFAULT_HOST = os.getenv("MCP_HOST", "0.0.0.0")
DEFAULT_PORT = int(os.getenv("MCP_PORT", "3002"))
DEFAULT_TRANSPORT = os.getenv("MCP_TRANSPORT", "streamable-http")


class BiotiteMCP(FastMCP, StructureServer, SequenceServer, DatabaseServer):
    """Biotite MCP Server with structural bioinformatics tools."""
    
    def __init__(
        self, 
        name: str = "Biotite MCP Server",
        prefix: str = "biotite_",
        **kwargs
    ):
        """Initialize the biotite tools with FastMCP functionality."""
        super().__init__(name=name, **kwargs)
        
        self.prefix = prefix
        self._register_biotite_tools()
    
    def _register_biotite_tools(self):
        """Register biotite-specific tools from all server components."""
        
        # Register tools from each server component
        self._register_structure_tools()
        self._register_sequence_tools()
        self._register_database_tools()


def create_app():
    """Create the FastMCP application."""
    return BiotiteMCP()


def cli_app():
    """CLI entry point for the server."""
    app = create_app()
    app.run(transport=DEFAULT_TRANSPORT, host=DEFAULT_HOST, port=DEFAULT_PORT)


def cli_app_stdio():
    """CLI entry point for stdio transport."""
    app = create_app()
    app.run(transport="stdio")


def cli_app_sse():
    """CLI entry point for SSE transport."""
    app = create_app()
    app.run(transport="sse", host=DEFAULT_HOST, port=DEFAULT_PORT)


if __name__ == "__main__":
    cli_app_stdio() 
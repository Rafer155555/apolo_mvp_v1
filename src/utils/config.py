"""Utilidades de configuración."""
import yaml
from pathlib import Path
from typing import Any, Dict


def load_config(config_path: str = "config/config.yaml") -> Dict[str, Any]:
    """
    Carga la configuración desde un archivo YAML.
    
    Args:
        config_path: Ruta al archivo de configuración
        
    Returns:
        Diccionario con la configuración
    """
    path = Path(config_path)
    
    if not path.exists():
        raise FileNotFoundError(f"Archivo de configuración no encontrado: {config_path}")
    
    with open(path, "r", encoding="utf-8") as f:
        config = yaml.safe_load(f)
    
    return config


def get_path(config: Dict[str, Any], path_key: str) -> Path:
    """
    Obtiene una ruta de la configuración.
    
    Args:
        config: Diccionario de configuración
        path_key: Clave de la ruta (ej: 'data.raw')
        
    Returns:
        Path objeto
    """
    keys = path_key.split(".")
    value = config
    
    for key in keys:
        value = value[key]
    
    return Path(value)